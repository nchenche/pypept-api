"""Failure tracking for RDKit embedding calls (plan §7).

``EmbedLog`` collects one structured entry per embedding call (plus notices, fallbacks and
validation results), keeps running totals, derives plain-language hints, and forwards every
kept entry to an optional *sink* (e.g. a MongoDB writer). Sink errors never interrupt
embedding. The log stays JSON-serialisable.
"""

from __future__ import annotations

import time
from collections import Counter
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Protocol

from app.lib.embedding.capabilities import BOUNDS_INCONSISTENT, WALL_TIMEOUT, get_capabilities

LOG_SCHEMA_VERSION = 1
MAX_ENTRIES = 5000

RESTRAINT_CAUSES = ("INITIAL_COORDS", "FIRST_MINIMIZATION", "MINIMIZE_FOURTH_DIMENSION")
STEREO_CAUSES = ("CHECK_CHIRAL_CENTERS", "CHECK_CHIRAL_CENTERS2", "FINAL_CHIRAL_BOUNDS", "CHECK_TETRAHEDRAL_CENTERS")
TIMEOUT_CAUSES = ("EXCEEDED_TIMEOUT", WALL_TIMEOUT)

CAUSE_GLOSSARY: Dict[str, Dict[str, str]] = {
    "INITIAL_COORDS": {
        "label": "Initial coordinates",
        "explanation": "Could not generate starting coordinates that fit the distance limits.",
        "hint": "Restraints inconsistent with the molecule (impossible template distances, wrong mapping, "
                "cis/trans conflict), or a template far from the origin.",
    },
    "FIRST_MINIMIZATION": {
        "label": "First minimization",
        "explanation": "The first fit to the distance limits did not converge.",
        "hint": "Conflicting restraints; check the pre-flight conflicts of the template mapping.",
    },
    "CHECK_TETRAHEDRAL_CENTERS": {
        "label": "Tetrahedral centres",
        "explanation": "An sp3 centre came out flattened or inverted.",
        "hint": "Strained rings or restraints squeezing a centre.",
    },
    "CHECK_CHIRAL_CENTERS": {
        "label": "Chiral centres",
        "explanation": "A stereocentre came out with the wrong handedness.",
        "hint": "Stereo mismatch between template and design (D/L), wrong atom mapping; also more frequent "
                "for large molecules.",
    },
    "MINIMIZE_FOURTH_DIMENSION": {
        "label": "4th-dimension minimization",
        "explanation": "Removing the 4th dimension failed.",
        "hint": "Restraints only satisfiable in 4D (geometric inconsistency), or a very large molecule.",
    },
    "ETK_MINIMIZATION": {
        "label": "Torsion refinement",
        "explanation": "Torsion-preference refinement failed.",
        "hint": "Torsion preferences fight the restraints; macrocycle strain.",
    },
    "FINAL_CHIRAL_BOUNDS": {
        "label": "Final chiral volumes",
        "explanation": "Final chiral volumes out of bounds.",
        "hint": "Stereo inconsistency or strain.",
    },
    "FINAL_CENTER_IN_VOLUME": {
        "label": "Final centre check",
        "explanation": "A centre is not inside the volume of its neighbours.",
        "hint": "Distorted centres; strain.",
    },
    "LINEAR_DOUBLE_BOND": {
        "label": "Linear double bond",
        "explanation": "A double bond end became linear.",
        "hint": "Strain around a double bond.",
    },
    "BAD_DOUBLE_BOND_STEREO": {
        "label": "Double-bond stereo",
        "explanation": "E/Z came out wrong.",
        "hint": "Double-bond stereo conflicts with the restraints.",
    },
    "CHECK_CHIRAL_CENTERS2": {
        "label": "Chiral centres (2nd check)",
        "explanation": "Second chirality check failed.",
        "hint": "As for chiral centres.",
    },
    "EXCEEDED_TIMEOUT": {
        "label": "Timeout",
        "explanation": "The time limit of one RDKit call was reached.",
        "hint": "Molecule too large or restraints too hard; raise the timeout or use local rebuild.",
    },
    BOUNDS_INCONSISTENT: {
        "label": "Restraints rejected",
        "explanation": "RDKit rejected the distance limits before sampling (triangle smoothing failed).",
        "hint": "Template distances impossible for this molecule; check the pre-flight conflicts.",
    },
    WALL_TIMEOUT: {
        "label": "Timeout (measured)",
        "explanation": "The call lasted at least its time limit (this RDKit version does not report timeouts).",
        "hint": "As for timeout.",
    },
}


def glossary() -> List[Dict[str, str]]:
    """Causes known to the installed RDKit, then the synthetic ones, with explanations."""
    codes = list(get_capabilities().failure_causes) + [BOUNDS_INCONSISTENT, WALL_TIMEOUT]
    return [
        {"code": code, **CAUSE_GLOSSARY.get(code, {"label": code, "explanation": "", "hint": ""})}
        for code in codes
    ]


def _now_iso() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds").replace("+00:00", "Z")


@dataclass
class EmbedCallRecord:
    mode: str                                 # no_template | global_restrained | local_rebuild
    stage: str                                # embedding | ss_preset | fragment | debug_attempt
    num_atoms: int
    conformers_requested: int
    conformers_obtained: int
    elapsed_s: float
    outcome: str                              # success | partial | failed
    seed: Optional[int] = None
    iteration: Optional[int] = None
    total_iterations: Optional[int] = None
    fragment_id: Optional[str] = None
    residue_range: Optional[List[str]] = None
    anchors_used: Optional[int] = None
    anchors_total: Optional[int] = None
    mapping_ratio: Optional[float] = None
    max_iterations: Optional[int] = None
    timeout_s: Optional[float] = None
    timeout_enforced: Optional[bool] = None
    failure_counts: Dict[str, int] = field(default_factory=dict)
    synthetic_cause: Optional[str] = None
    params_hash: Optional[str] = None

    def to_entry(self) -> Dict[str, Any]:
        return {"type": "embed_call", **asdict(self)}


class LogSink(Protocol):
    def header(self, header: Dict[str, Any]) -> None: ...
    def append(self, entry: Dict[str, Any]) -> None: ...
    def finish(self, summary: Dict[str, Any], outcome: str) -> None: ...


def compute_hints(calls: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Plain-language hints from the embed-call entries (thresholds from plan §7.3)."""
    hints: List[Dict[str, Any]] = []
    if not calls:
        return hints
    totals: Counter = Counter()
    restrained: Counter = Counter()
    for c in calls:
        totals.update(c.get("failure_counts") or {})
        if c.get("anchors_used"):
            restrained.update(c.get("failure_counts") or {})
    total_failures = sum(totals.values())

    restrained_total = sum(restrained.values())
    restraint_share = sum(restrained[c] for c in RESTRAINT_CAUSES) / restrained_total if restrained_total else 0.0
    if restrained_total >= 10 and restraint_share > 0.5:
        hints.append({
            "code": "restraints_inconsistent",
            "message": "Most failures happen while fitting the template restraints: the template distances are "
                       "probably inconsistent with the designed molecule (mapping, cis/trans, chirality, clashes).",
            "evidence": {"share": round(restraint_share, 3), "failures": restrained_total},
        })

    stereo_share = sum(totals[c] for c in STEREO_CAUSES) / total_failures if total_failures else 0.0
    if total_failures >= 10 and stereo_share > 0.3:
        hints.append({
            "code": "stereo_mismatch",
            "message": "Many attempts fail on chirality checks: look for a D/L mismatch with the template, a wrong "
                       "atom mapping, or size effects on very large molecules.",
            "evidence": {"share": round(stereo_share, 3), "failures": total_failures},
        })

    timed_out = [c for c in calls if (c.get("failure_counts") or {}).get("EXCEEDED_TIMEOUT")
                 or c.get("synthetic_cause") == WALL_TIMEOUT]
    if len(timed_out) >= 2 and len(timed_out) * 2 >= len(calls):
        hints.append({
            "code": "timeouts",
            "message": "Most calls reached their time limit: increase the timeout or, with a template, use the "
                       "local rebuild mode.",
            "evidence": {"timed_out_calls": len(timed_out), "calls": len(calls)},
        })

    rejected = [c for c in calls if c.get("synthetic_cause") == BOUNDS_INCONSISTENT]
    if rejected:
        hints.append({
            "code": "impossible_restraints",
            "message": "RDKit rejected the distance limits before sampling: some template distances are impossible "
                       "for this molecule.",
            "evidence": {"rejected_calls": len(rejected)},
        })
    return hints


class EmbedLog:
    """In-memory log of one job; forwards kept entries to ``sink``."""

    def __init__(self, *, job_id: Optional[str] = None, sink: Optional[LogSink] = None,
                 max_entries: int = MAX_ENTRIES):
        self.job_id = job_id
        self.sink = sink
        self.max_entries = max_entries
        self.header: Dict[str, Any] = {}
        self.entries: List[Dict[str, Any]] = []
        self.total_entries = 0
        self.truncated = False
        self.started_at = _now_iso()
        self.finished_at: Optional[str] = None
        self.outcome: Optional[str] = None
        self.fallbacks: List[Dict[str, Any]] = []
        self.sink_errors = 0
        self._t0 = time.monotonic()
        self._calls: List[Dict[str, Any]] = []   # compact copies kept for totals/hints even when truncated

    # -- sink helpers -------------------------------------------------------
    def _sink(self, method: str, *args: Any) -> None:
        if self.sink is None:
            return
        try:
            getattr(self.sink, method)(*args)
        except Exception:
            self.sink_errors += 1

    # -- writing --------------------------------------------------------------
    def start(self, *, mode: str, options: Optional[Dict[str, Any]] = None,
              fingerprint: Optional[str] = None, sources: Optional[Dict[str, str]] = None,
              notices: Optional[List[Dict[str, Any]]] = None) -> None:
        self.header = {
            "schema_version": LOG_SCHEMA_VERSION,
            "job_id": self.job_id,
            "mode": mode,
            "started_at": self.started_at,
            "rdkit": get_capabilities().to_dict(),
            "options_fingerprint": fingerprint,
            "options": options,
            "option_sources": sources,
        }
        self._sink("header", dict(self.header))
        for notice in notices or []:
            self.notice(notice.get("code", "notice"), **{k: v for k, v in notice.items() if k != "code"})

    def add(self, entry: Dict[str, Any]) -> Dict[str, Any]:
        self.total_entries += 1
        entry = {"seq": self.total_entries, "ts": _now_iso(), **entry}
        if entry.get("type") == "embed_call":
            self._calls.append({k: entry.get(k) for k in (
                "failure_counts", "synthetic_cause", "anchors_used", "elapsed_s", "conformers_obtained", "outcome")})
        if len(self.entries) < self.max_entries:
            self.entries.append(entry)
            self._sink("append", entry)
        elif not self.truncated:
            self.truncated = True
        return entry

    def record_call(self, record: EmbedCallRecord) -> Dict[str, Any]:
        return self.add(record.to_entry())

    def notice(self, code: str, **details: Any) -> Dict[str, Any]:
        return self.add({"type": "notice", "code": code, "details": details})

    def fallback(self, from_mode: str, to_mode: str, reason: str) -> Dict[str, Any]:
        item = {"from": from_mode, "to": to_mode, "reason": reason}
        self.fallbacks.append(item)
        return self.add({"type": "fallback", **item})

    # -- reading --------------------------------------------------------------
    def summary(self) -> Dict[str, Any]:
        totals: Counter = Counter()
        synthetic: Counter = Counter()
        for c in self._calls:
            totals.update(c.get("failure_counts") or {})
            if c.get("synthetic_cause"):
                synthetic[c["synthetic_cause"]] += 1
        return {
            "mode": self.header.get("mode"),
            "outcome": self.outcome,
            "embed_calls": len(self._calls),
            "failed_calls": sum(1 for c in self._calls if c.get("outcome") == "failed"),
            "conformers_obtained": sum(c.get("conformers_obtained") or 0 for c in self._calls),
            "embed_s": round(sum(c.get("elapsed_s") or 0.0 for c in self._calls), 3),
            "wall_s": round(time.monotonic() - self._t0, 3),
            "failure_totals": dict(totals.most_common()),
            "synthetic_totals": dict(synthetic.most_common()),
            "fallbacks": list(self.fallbacks),
            "hints": compute_hints(self._calls),
            "total_entries": self.total_entries,
            "truncated": self.truncated,
        }

    def finish(self, outcome: str) -> Dict[str, Any]:
        self.outcome = outcome
        self.finished_at = _now_iso()
        summary = self.summary()
        self._sink("finish", summary, outcome)
        return summary

    def to_dict(self) -> Dict[str, Any]:
        return {
            **self.header,
            "finished_at": self.finished_at,
            "outcome": self.outcome,
            "summary": self.summary(),
            "entries": list(self.entries),
            "truncated": self.truncated,
        }
