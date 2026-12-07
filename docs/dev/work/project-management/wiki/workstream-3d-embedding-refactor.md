Refactor of the 3D conformer generation in `pypept-api`, plus its controls in the editor.
Finished 2026-11-20, merged into `development` 2026-12-02.

## Why

Long peptides (≥ 40 residues) and real template-based jobs often failed or ran for hours: several
tuning parameters never reached RDKit, failures were silent, and a template job re-embedded the whole
molecule even when only one residue differed from the template.

## What changed

- **Shared embedding options**: one documented option set (schema + presets) used by every 3D
  endpoint, resolved server-side with the source of each value; a validate endpoint lets the editor
  show resolved values live. The editor got an **options dialog** (gear button next to *Generate 3D*).
- **Failure log**: every RDKit embedding call is recorded (parameters, outcome, failure counts) in a
  per-job log, stored with the job and shown in a **log dialog** in the editor.
- **Local rebuild (mode A, new default for template jobs)**: residues identical to the template (by
  chemistry, not names) keep the template geometry; only edited/missing parts are embedded as small
  fragments, grafted back, then minimised under restraints and validated.
- **Restrained global embedding (mode B)** with size-aware timeouts, used for heavy rebuilds and as a
  fallback; the mapping summary in the editor shows the rebuild plan per residue.
- Dead code removed (`app/lib/conformer.py` −356 lines).

## Key numbers

| Benchmark | Before | After |
|---|---|---|
| Template runs (28 cases × 3 seeds) | 55/84 succeed | **84/84** (mode A default), kept atoms 0.16–0.30 Å from the template |
| 40-mers, no template | 0/12 | **12/12** |
| 8FLQ chain P (PTH 1–34) as template | 0/12 | **12/12** |

Backend: 570 tests after the final step (2 known failures, pre-existing). Frontend: +65 tests over the
three editor steps.

## Links

- Epic [#417](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/417)
  (17 Tasks, 2 open follow-ups: [#435](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/435),
  [#436](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/436))
- [Plan and benchmarks on GitHub](https://github.com/nchenche/pypept-api/blob/development/docs/dev/work/embedding-refactor/plan.md)
