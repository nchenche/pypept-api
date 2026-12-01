# Secondary-structure constraints: study (2026-11-20)

Status: **study done**; the workstream plan is [`plan.md`](plan.md), progress in [`status.md`](status.md).
Probe scripts and raw results are in
[`probes/`](probes/) and [`results/`](results/).

## 1. Question

A user can give secondary-structure (SS) constraints per residue: `H` (helix), `E` (strand), `-`
(coil / "random"). This study asks three things:

- How does the no-template path apply these constraints since the embedding refactor?
- How good is the final geometry?
- Why is a constrained job often slower than an embedding on a 3D template, and can that be fixed?

## 2. How SS constraints work today

`generate_conformer` in `app/services/pypept_service.py` runs in mode `no_template`. The embedding
refactor kept this path unchanged on purpose (plan §6 of `embedding-refactor`).

1. **Pregeneration.** After protonation the molecule has no conformer, so
   `preset_backbone_dihedrals` (`app/lib/conformer.py`) embeds the **whole molecule** once: ETKDG with
   random coordinates, `enforce_chirality=True`, no timeout.
2. **Presetting.** φ/ψ are set from the code: `H` = (−57°, −47°), `E` = (−120°, 120°), mirrored for
   D residues. Every ω is set to 180°. Bonds inside a ring are skipped silently.
3. **Anchors.** The N, CA, C and O atoms of **every** residue go into one coordMap at their preset
   positions, coil residues included.
4. **Embedding.** `iterative_embed` holds 100%, then 90%, 80% and 50% of the anchors (random
   subsets), up to 90 attempts.

When every residue is `-`, the frontend sends `ss_constraints: null`, and the job is a plain
unconstrained embedding.

Fixed during this study (commit `98c4db4`): without protonation, or when protonation failed, the
molecule kept its flat 2D depiction. Steps 2–4 then ran on the flat drawing (N–CA–C ≈ 120°). The
preset step now replaces a non-3D conformer and logs the notice `ss_preset_flat_conformer`.

## 3. Method

- **Peptides.** The `embedding-refactor` benchmark peptides: helix-friendly sequences of 10/20/30/40
  residues, with a Pro and a disulfide (Cys2–Cys(2+L/2)). Each length was also run **without** the
  disulfide (Cys → Ala).
- **Patterns.** `none`, all-`H`, all-`E`, `capH` (`-H…H-`), `halfH` (first half `H`, rest `-`). Two
  seeds each, 80 runs per variant, wall cap 1800 s.
- **Metrics.**
  - Wall time, and the time of each embedding call (from the job's `EmbedLog`).
  - φ/ψ error on constrained residues.
  - Helix i→i+4 O···N distances: "H-bond OK" means 2.7–3.3 Å.
  - Heavy-atom clashes: pairs more than 3 bonds apart and closer than 2.5 Å.
  - Stereocentres whose CIP label from 3D differs from the input.
- **Variants.**
  - `current`: production code at `98c4db4`.
  - `seg_bounds` (v2): prototype with ideal geometry. The SS segments become distance bounds
    within each segment only; no coordMap, no pregeneration.
  - `v3`: like v2, but the largest segment is held by coordMap (ideal coordinates).
- **Load.** The host has 32 cores and the runs used 8–20 concurrent processes. `current` and v2 ran
  concurrently, under the same load. v3 (22 runs) ran later, beside the end of the `current` sweep.
  Times are comparable within about ±30%; the gaps reported below are larger than that.

## 4. Findings

### F1. Pregeneration takes most of the time

It is a full embedding of the whole molecule, used only for its backbone coordinates. Side chains
are not anchored, so the final embedding places them randomly with or without it.

| Length | SS job, median | of which pregeneration | Unconstrained job, median |
|---|---|---|---|
| 10 | 4 s | 2 s (46–49%) | 2–3 s |
| 20 | 43–46 s | 25 s (55–62%) | 17–31 s |
| 30 | 134–241 s | 78–117 s (63%) | 34–66 s |
| 40, with disulfide | 743 s | 641 s (87%) | 99 s |
| 40, no disulfide | **8/8 runs did not finish in 30 min** | – | 88 s |

The pregeneration runs with `enforce_chirality=True` and no timeout. Embedding the L40 molecule
alone took 97–260 s (`results/preset_timing.jsonl`).

### F2. The final backbone is the preset backbone, with poor helix geometry

At a 100% anchor ratio the backbone is fixed: the embedding only places side chains and H atoms.
The φ/ψ values are exact, but the bond angles come from the random pregenerated conformer, and their
errors add up along the chain:

- helix H-bonds OK: 64/216 (no disulfide) and 31/388 (with disulfide);
- 23 O···N distances are too short (< 2.6 Å);
- up to 26 heavy-atom clashes per structure (median 3.5).

### F3. Coil residues are not free

A `-` residue inside a mixed pattern keeps the backbone of the random pregenerated conformer, and
that backbone is anchored. The only variation comes from the random anchor subsets at lower ratios.

### F4. SS inside rings is silently ignored, and can be impossible

- In a disulfide or head-to-tail loop, dihedral setting is skipped because the bonds are in a ring.
  The atoms are still anchored at their random positions.
- A continuous helix across Cys2–Cys12 cannot exist: its CA atoms would be ~15 Å apart, and a
  disulfide needs ≤ 6.5 Å. Nothing tells the user.

### F5. Distance bounds alone cannot tell left- from right-handed

v2 encodes each segment as intra-segment distances, and a mirror image has the same distances:

- **Without CB atoms**, parts of helices came out left-handed (αL), with correct stereochemistry.
- **With CB anchors**, the whole molecule sometimes came out mirrored: all stereocentres inverted.
  Reflecting the coordinates (z → −z) repairs that.
- **Partial inversions** (6–9 centres) need a new attempt. This happened in 42–60% of the
  embeddings for L20–L40, which makes v2 slow (L30 no disulfide: 170–850 s).

`enforce_chirality=True` avoids the inversions but was slower in a probe (33–97 s versus 33–47 s
on L20). The plain unconstrained embedding never inverted stereo: 0 of 16 calls.

### F6. v3 is faster and gives near-ideal helices

v3 = ideal-geometry segments, largest segment by coordMap, other segments as bounds, no
pregeneration. On the same 22 runs:

| Case (2 seeds) | current | v3 |
|---|---|---|
| L20 + disulfide, all-H | 38–47 s | 15–18 s |
| L30 no disulfide, H / capH / halfH / E | 104–145 s | 32–86 s |
| L40 no disulfide, H / capH / halfH | **fail (> 1800 s)** | 79–241 s |
| L40 + disulfide, all-H | 526–951 s | 128–135 s |
| L40 + disulfide, all-E | 534–956 s | 94–358 s |
| L40 no disulfide, all-E | fail | **fail** (see F7) |

Geometry:

- without a disulfide: helix H-bonds 294/294 OK, φ/ψ within 0–1° of target;
- clash median 1, and 0 inverted stereocentres;
- no mirror retries were needed.

With a disulfide, the in-loop helix segment is impossible (F4). v3 drops it explicitly: the prototype
lists dropped segments. The H-bond count is lower there (40/104) because the dropped windows count
as misses.

Versus a template job in mode A (`embedding-refactor` benchmark: L40 16–87 s), v3 is still about
2–5× slower. Its remaining cost is one ETKDG call on the whole molecule (~70–130 s on L40), the same
as an unconstrained embedding. Going further would need fragment-wise side-chain building, as in
mode A. That is not trivial: a backbone-only template makes every residue "rebuilt", which ends up
as one big fragment.

### F7. A long isolated strand fails whatever the variant

L40 without a disulfide, all-`E`, is an extended strand of ~130 Å.

- With random coordinates, RDKit's **first minimisation** fails ~6,400 times in 600 s.
- With the eigenvector start, it fails on INITIAL_COORDS instead.
- L30 all-`E` (89 Å) embeds in 38 s.

A fully extended 40-residue isolated strand is not physical. Options:

- cap the length of a coordMap segment and hold the rest by bounds;
- or warn about it.

## 5. Proposed design (input for `/work-new`)

New no-template SS method `ideal_segments`, behind an option. `legacy` stays available, and is the
default until the benchmark passes.

1. **Ideal SS builder.**
   - NeRF with Engh–Huber geometry: N, CA, C, O and CB, with L/D handling and Pro φ = −65°.
   - Segments = maximal runs of the same `H`/`E` code, split where the backbone enters or leaves a
     ring.
   - Unit tests: ideal helix O···N 3.09 Å, strand rise 3.3 Å per residue.
2. **Feasibility.**
   - Add segments longest first. Keep a segment only if triangle smoothing still succeeds.
   - Log `ss_segment_dropped` with the residue range and the reason (ring, or conflict with another
     segment).
3. **Embedding.**
   - Hold the largest segment by coordMap and the others by bounds (±0.25 Å), with no
     pregeneration.
   - Stereo check after each call: reflect if most centres are inverted; retry if some are.
   - Size-aware timeout, as in the other modes.
4. **Validation.** Report the H-bond fraction, the φ/ψ error and clashes in the job log, as mode A
   does.
5. **Benchmark.** Add SS scenarios to `scripts/bench_embedding.py`, built from `probes/`.
6. **Later, optional.**
   - Restrained minimisation (`app/lib/embedding/minimize.py`) for the remaining clashes.
   - The long-strand case (F7).
   - Frontend: show dropped segments in the log dialog, and an option in the embedding dialog.

## 6. Questions for the user before planning

1. **Meaning of `-`.**
   - "Free" (not anchored), as in v3: the coil is sampled by ETKDG.
   - Or "random but held", as today (anchored at a random pregenerated backbone).
2. **Impossible segments** (e.g. a helix across a disulfide loop):
   - drop them with a log notice (v3);
   - fail the job;
   - or shorten them to the largest feasible part.
3. **Default.** Switch the no-template SS default to `ideal_segments` once the benchmark passes,
   or keep it opt-in?
4. **Scope.** Include restrained minimisation and the long-strand fix, or leave them as follow-ups?

### Answers (2026-12-01), to record as `Qn` decisions in `plan.md`

1. `-` is **free**: coil residues are not anchored, and ETKDG samples them (applies to
   `ideal_segments`; `legacy` keeps its anchored coil).
2. Impossible segments are **dropped with a log notice** (`ss_segment_dropped`).
3. `ideal_segments` ships **opt-in** (option `ss_method: legacy | ideal_segments`), then becomes the
   **default once the benchmark passes**, as a later step of the same workstream. `legacy` stays as a
   fallback option and may be removed in a later workstream.
4. Restrained minimisation and the long-strand case (F7) are **follow-ups**, out of scope.

## 7. Reproduce

From the repository root, with the project virtualenv:

```bash
python docs/dev/work/ss-constraints/probes/ss_study.py run /tmp/current.jsonl 8 1800      # current path
python docs/dev/work/ss-constraints/probes/ss_proto_run.py /tmp/v2.jsonl 8 1800           # v2
SS_PROTO_COORDMAP=1 SS_VARIANT=v3 \
  python docs/dev/work/ss-constraints/probes/ss_proto_run.py /tmp/v3.jsonl 8 1800 "L40-noss-H-,L30-noss-H-"
python docs/dev/work/ss-constraints/probes/summarize.py /tmp/current.jsonl /tmp/v3.jsonl
```

Environment variables of `ss_proto.py`:

- `SS_PROTO_CB=0` drops the CB anchors;
- `SS_PROTO_ENFORCE=1` turns on RDKit chirality enforcement;
- `SS_PROTO_COORDMAP=1` gives v3.

Raw results:

- `results/current.jsonl`, `results/seg_bounds_v2.jsonl` and `results/v3_coordmap_largest.jsonl`;
- `results/preset_timing.jsonl` (pregeneration call alone, with and without `enforce_chirality`).
