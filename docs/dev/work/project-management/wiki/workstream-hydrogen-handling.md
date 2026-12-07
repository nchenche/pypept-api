Protonation and hydrogen output made user-controllable, and the PDB output made readable by MD
preparation tools. `pypept-api` + `pypeptdb` + `pp-editor`. Finished 2026-12-04 on the `development`
branches.

## Why

Protonation (at the chosen pH) changes charges and hydrogen count; some users want it, others want the
neutral molecule, and some want the 3D files without hydrogens. The backend had query parameters for
both choices, but the editor hard-coded them (protonated, with hydrogens). Worse, the delivered PDB
put **all hydrogens after the last residue**, so every residue appeared twice in the `ATOM` records —
which breaks MD preparation tools (`tleap`, `pdb2gmx`) — and hydrogen names were misaligned.

## What changed

- **Editor switches**: *Protonation* next to the pH slider (off = neutral form, slider disabled) and
  *Hydrogens* in the 3D header. Both persist, participate in the "3D is stale" check, and are restored
  when a job is resumed. A failed protonation now falls back to the neutral form with a visible notice.
- **Consistent API defaults**: `is_protonated=true` on every 2D/3D endpoint (previously inconsistent);
  the protonation/AddHs logic is shared by all 3D paths (one previously crashed instead of falling
  back).
- **Residue-contiguous output**: one block per residue in PDB order (`N, CA, C, O`, side chain, `OXT`,
  then that residue's hydrogens), shared by all export formats.
- **wwPDB hydrogen names**, correct column alignment, unique names in generic-named monomers,
  side-chain amide names (`HD21/HD22`, `HE21/HE22`), and a TRP `CD1`/`CD2` fix upstream in `pypeptdb`.

## Key numbers

- AmberTools `tleap` and GROMACS `pdb2gmx -ignh` now read the delivered PDBs directly (probe on 4 test
  peptides).
- Backend: 633 → 658 tests (+25; 2 known failures, pre-existing). Frontend: 193 tests (+9), same 4
  pre-existing failures.

Out of scope (follow-ups): force-field residue/atom naming flavours
([#465](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/465)) and
report atom indices matching the delivered files
([#466](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/466)).

## Links

- Epic [#459](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/459) (5 Tasks)
- [Plan on GitHub](https://github.com/nchenche/pypept-api/blob/development/docs/dev/work/improvement-hydrogenation-handling/plan.md)
