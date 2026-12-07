Secondary-structure constraints (`H` helix, `E` strand, `-` coil) rebuilt on **ideal-geometry
segments** in `pypept-api`, with the quality surfaced in the editor. Finished 2026-12-01 (toolbar
button 2026-12-02), merged into `development` 2026-12-02.

## Why

A job with SS constraints first embedded the whole molecule once ("pregeneration") only to read back a
random backbone, then anchored every backbone atom on it. That pregeneration took 46–87% of the job
time; a 40-mer helix without disulfide never finished within 30 minutes. The helices had poor geometry
(hydrogen bonds OK: 64/216), coil residues were frozen on a random backbone, and SS inside rings was
silently ignored.

## What changed

- **`ideal_segments` method (now the default)**: each helix/strand segment is built with ideal φ/ψ
  geometry — the largest one anchors coordinates, the others constrain distances — with no
  pregeneration. The previous method remains available as `legacy`.
- **Coil means free** (Q1): `-` residues are sampled by the embedding, not anchored.
- **Infeasible segments** (e.g. a helix across a disulfide loop) are dropped with a log notice instead
  of silently ignored; mirror-image results are detected (stereo check) and reflected back.
- **SS quality report** per job: helix hydrogen bonds intact, φ/ψ error, inverted stereocentres. The
  editor shows it in the embedding log dialog, and a toolbar alert appears when a segment was dropped
  or a check failed.

## Key numbers

| Metric | Legacy | Ideal segments |
|---|---|---|
| 40-mer helix variants, no disulfide | did not finish (1800 s cap) | 79–241 s |
| Helix hydrogen bonds OK | 64/216 | **294/294** |
| φ/ψ accuracy inside segments | random-backbone angles | within 0–1° |
| Overall speed | — | 1.6–7× faster |

Benchmark verdict: PASS (Q8); default switched. Backend: 612 tests after the default switch (2 known
failures, pre-existing).

## Links

- Epic [#437](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/437)
  (7 Tasks; open follow-ups
  [#445](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/445),
  [#446](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/446),
  [#447](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/447),
  [#448](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/448),
  [#449](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/449))
- [Plan, study and benchmark on GitHub](https://github.com/nchenche/pypept-api/blob/development/docs/dev/work/ss-constraints/plan.md)
