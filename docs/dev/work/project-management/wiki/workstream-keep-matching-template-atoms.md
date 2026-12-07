A focused fix in the local-rebuild pipeline (`pypept-api` only): a residue whose template merely lacks
some designed atoms now keeps **every atom the template does have**. Finished and merged into
`development` 2026-12-02. Follow-up of the
[Template 3D viewer](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/template-3d-viewer)
workstream (its fit colouring exposed the problem).

## Why

In local rebuild (mode A), a residue classified `missing_atoms` — the template lacks a few designed
atoms — kept only its backbone, and the **whole side chain was re-embedded**, even the atoms the
template has. The common case: a design whose C-terminal residue sits inside the template chain, so the
design has a terminal OXT the template lacks. On 1YCR `E-T-F` (template chain B 17–22), the identical
Phe3 side chain was rebuilt up to 4.7 Å from the template and showed yellow/red in the fit view,
although nothing about it had changed.

## What changed

- A `missing_atoms` residue keeps all matched template atoms (backbone **and** side chain) as fixed
  coordinates; only the genuinely missing atoms (e.g. the OXT) are placed.
- Residues with real geometry issues (stereo or hybridisation mismatch) still rebuild the side chain,
  and their reasons are now reported alongside `missing_atoms`.
- Routing, mode B and the rebuild-fraction rules are unchanged.

## Key numbers (1YCR `E-T-F` probe, 3 seeds)

| Metric | Before | After |
|---|---|---|
| Atoms grafted for Phe3 | 8 (whole side chain) | **1** (OXT only) |
| Phe3 side-chain RMSD to template | 4.50 / 4.67 / 4.50 Å | **0.203 / 0.204 / 0.204 Å** |
| Kept atoms measured in the fit | 20 | 27 |

Mode-A benchmark (28 template cases × 2 seeds): 56/56 successes before **and** after, times within
noise. Backend: 629 tests (2 known failures, pre-existing).

## Links

- Epic [#456](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/456) (2 Tasks)
- [Plan on GitHub](https://github.com/nchenche/pypept-api/blob/development/docs/dev/work/keep-matching-atoms/plan.md)
