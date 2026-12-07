The 3D viewer learned to separate **setting up a template** from **judging the result**, with a
per-residue fit measured by the backend. Frontend `pp-editor` + one backend step in `pypept-api`.
Finished and merged into `development` 2026-12-02.

## Why

One set of switches served two jobs. All template chains were always drawn (overload on large
templates), the overlay switch and opacity were hidden in a side panel, the template could not be
shown solid or hidden, the fit was a single RMSD buried in the log dialog, and a template uploaded
before any conformer was invisible (hidden behind the "Click Generate 3D…" placeholder).

## What changed

- **Empty-viewer fix**: a template loaded before the first conformer is now visible and focused.
- **Setup view**: only the chosen chain(s) are shown; the other chains are hidden by default ("Show
  other chains" shows them faint). The camera follows the chosen chain.
- **Peptide / Both / Template control** on the 3D toolbar (replaces the overlay switch), with opacity
  5–100% and a "Lock camera" option.
- **Per-residue template fit, measured by the backend** on the exact atom pairs the job used: backbone
  and side-chain deviation per residue, binned green (< 0.5 Å) / yellow (< 1.5 Å) / red (≥ 1.5 Å).
- **Fit display**: in *Both* view the conformer is coloured by fit, the template turns grey,
  rebuilt/edited residues render as ball-and-stick, hovering shows the per-residue numbers, and the
  log dialog gains a "Template fit" section (global, kept, bins, worst residues).

## Key numbers

- Backend fit report: 11 new tests; computing it costs ~0.3 s on a 36-mer mode-B job.
- Frontend: 127 → 171 tests over the four viewer steps (same 4 pre-existing failures).
- Example (1YCR `E-T-F` job): summary "Fit: backbone 0.20 Å · side chain 0.64 Å"; the outlier it
  exposed (a rebuilt identical side chain at 1.25 Å) led to the follow-up workstream
  [Keep matching template atoms](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/keep-matching-template-atoms).

## Links

- Epic [#450](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/450) (5 Tasks)
- [Plan on GitHub](https://github.com/nchenche/pypept-api/blob/development/docs/dev/work/template-viewer/plan.md)
