# Secondary-structure constraints: ideal-geometry segments — plan

Status: **approved** 2026-12-01 (decision rounds 1–2: Q1–Q7; Q8 after the step-5 benchmark). Live progress: [`status.md`](status.md).
Epic: OP#437 ([PEP-EDIT](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/437), closed; steps and follow-ups are its children and relations).
Scope: pypept-api (`app/lib/embedding/`, `app/services/pypept_service.py`, `scripts/bench_embedding.py`);
pp-editor frontend for step 7. Background and measurements: [`study.md`](study.md).

Problem: a no-template job with SS constraints (`H` helix, `E` strand, `-` coil) first embeds the whole
molecule once ("pregeneration") only to read back a random backbone. It then sets φ/ψ on it and anchors
every backbone atom. The pregeneration takes 46–87% of the job time, and L40 without a disulfide never
finishes within 30 min. Helices have poor geometry (helix H-bonds OK 64/216), coil residues are held on
a random backbone, and SS inside rings is ignored without telling the user.

### Decisions

| # | Topic | Decision |
|---|---|---|
| Q1 | Meaning of `-` | **Free.** Coil residues are not anchored; ETKDG samples them. Applies to `ideal_segments`; `legacy` keeps its anchored coil. |
| Q2 | Impossible segments (e.g. a helix across a disulfide loop) | **Dropped, with a log notice** `ss_segment_dropped` (residue range + reason). The job continues. |
| Q3 | Default method | `ideal_segments` ships **opt-in**, then becomes the **default once the benchmark passes** (§5), in a later step. `legacy` stays as a fallback option; it may be removed in a later workstream. |
| Q4 | Scope | Restrained minimisation and the long isolated strand (study F7) are **follow-ups**, out of scope. |
| Q5 | Option placement | **`embedding.ss_method`** and **`embedding.ss_bounds_tolerance`** (modes `no_template`) in the existing section, so the frontend dialog renders them without a section change. |
| Q6 | Frontend | **Yes, last step** (step 7, pp-editor): dropped-segment notices in the log dialog; check the `ss_method` control. |
| Q7 | Branch | **New branch `improvement/ss-ideal-segments`** from `6b1410e` (current HEAD of `improvement/conformer-generation-for-longer-peptides`, not yet merged). |
| Q8 | §5 verdict (step 5) | **Pass; switch the default in step 6.** The strict time criterion fails on 3 cases: two L10 disulfide cases (< 0.4 s slower with 2 seeds; a 4-seed recheck gives `ideal_segments` faster) read as noise, and `ss-L40-noss-E` (F7, both methods at the cap) exempt as for criterion 1. Results: [`bench/README.md`](bench/README.md). |

---

## 1. Current state (exploration report)

Call graph of a no-template job with SS constraints:

```
POST /api/core/... (conformer job) → app/tasks/conformer_tasks.py generate_conformer_task
  payload["ss_constraints"]  (list of strings, one per chain; null when every residue is "-")
  → app/services/pypept_service.py generate_conformer(biln, constraints, ..., embedding_options, embed_log)
      resolve_options(mode="no_template")                       app/lib/embedding/options.py
      get_molecule → protonate_romol_for_ph → Chem.AddHs
      if constraints:
        get_backbones(pp_mol, add_chirality=True)                app/lib/conformer.py
        preset_backbone_dihedrals(mol, backbone, dssp, embed_log)  per chain   (pregeneration + φ/ψ/ω)
        coord_maps = every N/CA/C/O of every residue at its preset position
      iterative_embed(mol, coord_maps, mapping_ratios=emb.attempt_schedule, ...)  app/lib/conformer.py
        → schedule.py embed loop (params_factory, accept hook, time budget) → runner.run_embed_call
```

Findings (numbers as in [`study.md`](study.md) §4):

1. **Pregeneration dominates** (F1): 46–87% of the job; L40 with disulfide 641 of 743 s (median);
   L40 without disulfide: 8/8 runs did not finish in 1800 s.
2. **Final backbone = preset backbone** (F2): exact φ/ψ but bond angles of a random conformer; helix
   H-bonds OK 64/216 (no disulfide), 31/388 (with); clash median 3.5, max 26.
3. **Coil is not free** (F3).
4. **SS inside rings** is skipped without notice, and some patterns are impossible (F4).
5. **Distance bounds are mirror-blind** (F5): a bounds-only encoding gives left-handed helices or a
   mirrored molecule; CB anchors + a CIP stereo check + reflection (z → −z) fix it.
6. **Prototype v3** (F6): ideal segments, largest one by coordMap, the rest by bounds, no
   pregeneration. 1.6–7× faster than `legacy`; L40 no disulfide H/capH/halfH 79–241 s instead of
   failing; helix H-bonds 294/294, φ/ψ within 0–1°, 0 inverted stereocentres, clash median 1.
7. **L40 all-E without disulfide fails** in every variant (F7), out of scope (Q4).
8. Reusable code:
   - `iterative_embed(..., params_factory=, accept=)` in `app/lib/conformer.py`: the attempt loop
     already takes a parameter factory (for a bounds matrix) and an `accept(mol, conf_id)` hook
     (`AcceptCheck`, `app/lib/embedding/schedule.py`), which can run the stereo check and reflect.
   - `build_embed_params(..., bounds_mat=, coord_map=)` (`params.py`), `default_bounds`,
     `_hbond_hydrogen_pairs`, `WIDEN_EPS`, `HBOND_H_O_LOWER` (`bounds.py`),
     `stereo_mismatches` / `graph_stereo` / `check_clashes` (`validate.py`),
     `effective_timeout_s` (`options.py`), `EmbedLog.notice` (`failures.py`).
   - Prototype code to port: [`probes/ss_proto.py`](probes/ss_proto.py) (`ideal_segment`,
     `segments`, `segment_bounds`, `_apply`, `_inverted`, `_reflect`) and
     [`probes/ss_metrics.py`](probes/ss_metrics.py).
9. **Options.** `EmbeddingOptions` fields carry `modes=`; the frontend renders the options dialog
   from `/api/core/molecules/embedding_options/schema`, but its section list is hard-coded
   (`SETTINGS_SECTION_KEYS = ['embedding', 'template', 'minimization', 'logging']` in
   `pp-editor/frontend/src/utils/embeddingOptions.js`). A field in `embedding` appears without a
   frontend change; a new section does not.
10. **Benchmark.** `scripts/bench_embedding.py` has scenarios (`legacy`, `C`, `B-*`, `A-*`) and
    no-template cases without SS. SS cases must be added.

## 2. Target design

### 2.1 Module `app/lib/embedding/ss_segments.py` (new)

```python
IDEAL = EnghHuber(...)  # N–CA 1.458, CA–C 1.525, C–N 1.329, C=O 1.231 Å; N–CA–C 111.2°, CA–C–N 116.2°,
                        # C–N–CA 121.7°, CA–C–O 120.8°; CB 1.530 Å, 110.5°, ±122.6° (L/D)

@dataclass
class SSSegment:
    chain: int; code: str; start: int; end: int          # residue indices in the chain, inclusive
    anchors: Dict[int, Point3D]                          # N, CA, C, O (+ CB on stereogenic CA)

@dataclass
class DroppedSegment:
    chain: int; code: str; start: int; end: int; reason: str   # "ring" | "conflict" | "too_short"

def ideal_backbone(phis, psis, chirality) -> List[Dict[str, np.ndarray]]      # NeRF, ω = 180°
def find_segments(mol, backbone_by_chain, constraints) -> Tuple[List[SSSegment], List[DroppedSegment]]
def segment_bounds(mol, segments, *, tolerance) -> Tuple[np.ndarray | None, List[SSSegment], List[DroppedSegment]]
def mirror_fix(mol, conf_id, reference) -> Dict[str, Any] | None   # accept hook: reflect / reject
```

- Segments: maximal runs (≥ 2 residues) of the same `H`/`E` code over amino-acid residues of one chain,
  split where the backbone enters or leaves a ring (disulfide or head-to-tail loop). Pro (N–CA in a
  ring) gets φ = −65°. Whether an in-ring segment is possible is decided by smoothing (next point).
- Feasibility: start from `default_bounds(mol)`; add segments longest first; keep one only if
  triangle smoothing still succeeds, else drop it as `conflict`.

### 2.2 Option

`embedding.ss_method: "legacy" | "ideal_segments"` (modes `no_template`; default `legacy` until
step 6), plus advanced `embedding.ss_bounds_tolerance` (Å, default 0.25) (Q5).

### 2.3 Service path (`generate_conformer`, `ss_method = ideal_segments`)

1. `find_segments` → `segment_bounds`; log `ss_segment_dropped` per dropped segment
   (`chain`, `code`, `residues "H12-20"`, `reason`).
2. No pregeneration. coordMap = anchors of the largest kept segment; the other kept segments are
   held by the bounds matrix (`params_factory` passes `bounds_mat`).
3. `iterative_embed` with the resolved schedule (ratios apply to the coordMap anchors), size-aware
   timeout, and `accept = mirror_fix`: if more than half of the stereocentres are inverted, reflect
   the conformer and re-check; reject (next attempt) if any remain inverted.
4. No kept segment → plain embedding (as when `ss_constraints` is null), with a notice.
5. After embedding: an `ss_quality` entry in the job log (helix H-bond fraction, φ/ψ MAE/max,
   heavy-atom clashes, segments kept/dropped), like mode A's `validation`.

### 2.4 Frontend (Q6)

Show `ss_segment_dropped` notices in the log dialog; expose `ss_method` in the embedding dialog.

## 3. Steps

| # | Repo | Title | Content | Behaviour change |
|---|---|---|---|---|
| 1 | pypept-api | Ideal SS builder | `ss_segments.py`: `ideal_backbone` (NeRF, L/D, Pro), `find_segments` (runs, ring split, multi-chain). Unit tests: helix O(i)···N(i+4) ≈ 3.0–3.1 Å, φ/ψ exact, strand rise 3.2–3.4 Å/residue, CB handedness (CIP of an ideal Ala). | none |
| 2 | pypept-api | Feasibility and bounds | `segment_bounds` (longest first, smoothing check, drop reasons), `mirror_fix` accept hook. Tests: disulfide-loop helix dropped as conflict; mirrored conformer reflected; partial inversion rejected. | none |
| 3 | pypept-api | Opt-in `ideal_segments` | Option `ss_method` (+ tolerance) with schema; `generate_conformer` branch (§2.3 points 1–4); notices; legacy path unchanged. Service tests on Ala-rich 10–20-mers (H, E, capH, with disulfide). | additive (opt-in) |
| 4 | pypept-api | SS quality report | `ss_quality` log entry and task report (§2.3 point 5), shared metric code with the benchmark. | additive (log fields) |
| 5 | pypept-api | SS benchmark | SS cases and scenarios `SS-legacy`, `SS-ideal` in `scripts/bench_embedding.py`; full run; results in `bench/` and §5 verdict. | none |
| 6 | pypept-api | Default switch | If §5 passes: `ss_method` default `ideal_segments`; `legacy` still selectable. Update tests, schema docs. Else: record why and stop. | **default changes** |
| 7 | pp-editor | Frontend | Dropped-segment notices in the log dialog; `ss_method` control if not rendered automatically. | UI |

## 4. Test plan

- Unit (step 1–2): pure geometry on small molecules (Ala₅, Ala₃-Pro-Ala₃, D-Ala), no Mongo.
- Service (step 3–4): `generate_conformer` with `embedding_options={"embedding": {"ss_method": "ideal_segments"}}`
  on SMILES/BILN peptides that do not need the monomer DB, or the `fake_db` fixture; assert no
  `ss_preset` call, notices, stereo intact, φ/ψ within 5° on kept segments.
- Legacy unchanged: `tests/test_ss_preset.py` keeps passing; existing option-schema tests updated.
- Full suite after each step: 573 tests, only the 2 known failures (status.md).

## 5. Benchmarks / acceptance criteria (gate for step 6)

Cases: lengths 10/20/30/40 × {disulfide, none} × patterns {H, E, capH, halfH} × 2 seeds, legacy vs
`ideal_segments`, 1800 s wall cap. `ideal_segments` passes when:

1. Success: every case that `legacy` embeds also embeds; L40 no-disulfide all-E may fail in both (F7).
2. Time: median wall ≤ `legacy` on every case, and ≥ 1.5× faster on the median of L ≥ 30 cases.
3. Geometry on kept helix segments: ≥ 90% of i→i+4 O···N distances in 2.7–3.3 Å; φ/ψ MAE ≤ 5°.
4. 0 inverted stereocentres; heavy-atom clash median ≤ `legacy`.

**Verdict (2026-12-01, step 5): PASS** (decision Q8). Speedup 2.25× on the median of L ≥ 30;
helix H-bonds 502/502 (legacy 104/592); φ/ψ MAE 0.0° (legacy 28.4°); 0 inverted stereocentres
(legacy 22/59 runs); clash median 1 (legacy 4). Strict exceptions to criterion 2: two L10 cases
(noise, recheck) and the F7 case. Details: [`bench/README.md`](bench/README.md).

## 6. Risks

- **Mirror images** (F5): if the stereo hook misses a case, wrong-handed helices ship. Mitigation:
  CB anchors, the CIP check on every accepted conformer, a test with a D-residue.
- **Load sensitivity** of benchmark times (study §3: ±30%): run legacy and new scenarios in the same
  sweep, same concurrency.
- **Option schema change** reaches the frontend dialog (finding 9); check that the dialog still
  validates.
- **Multi-chain constraints**: the prototype covered one chain; step 1 tests two chains.

## 7. Open questions

None. New questions get the next `Qn` row.
