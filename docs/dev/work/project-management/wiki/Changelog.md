What changed in PEP-EDIT, per version. A version groups the work merged into the `development`
branches that month. Each entry links its Epic (the step-by-step record) and its wiki page.

## 2026-12

All five entries were merged into `development` on 2026-12-02/04 and ship together with the next
deployment.

### 3D embedding refactor — [#417](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/417)

3D generation was rebuilt around explicit, documented **embedding options** and a per-job **failure
log**, both exposed in the editor. Template-based jobs get a new default pipeline, **local rebuild**:
only the residues that differ from the template are re-embedded, the rest keeps the template geometry.
Long peptides and real-world templates that used to fail now succeed (benchmark: 55/84 → 84/84
template runs; 40-mers without template 0/12 → 12/12).
[Details](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/3d-embedding-refactor).

### Secondary-structure constraints — [#437](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/437)

Helix/strand constraints are now built from **ideal geometry segments** instead of a slow pregenerated
random backbone. Jobs are 1.6–7× faster, 40-mer helices that never finished now take 1–4 minutes, and
helices come out with correct hydrogen bonding (294/294 vs 64/216). Coil (`-`) residues are now truly
free, infeasible segments are dropped with a notice, and the editor shows an **SS quality** report.
[Details](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/secondary-structure-constraints).

### Template 3D viewer — [#450](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/450)

The 3D viewer separates template **setup** (chosen chain only, other chains hidden or faint) from
result **comparison**: a Peptide / Both / Template control, opacity up to 100%, and per-residue
**fit colouring** (green/yellow/red by deviation from the template) with a fit summary and the worst
residues listed in the log dialog. A template uploaded before any conformer is now visible.
[Details](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/template-3d-viewer).

### Keep matching template atoms — [#456](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/456)

In local rebuild, a residue whose template merely lacks a few atoms (typically the C-terminal OXT) now
**keeps every atom the template has** and only the missing atoms are placed. Unchanged side chains are
no longer rebuilt: on the 1YCR probe the affected side chain went from 4.5 Å to 0.20 Å from the
template.
[Details](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/keep-matching-template-atoms).

### Hydrogen handling — [#459](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/459)

The editor gains a **Protonation** switch (protonate at the pH slider's value, or keep the neutral
form) and a **Hydrogens** switch (deliver the 3D files with or without hydrogens). The PDB output is
now residue-contiguous (hydrogens inside their residue, wwPDB atom names, correct column alignment),
so MD preparation tools (AmberTools `tleap`, GROMACS `pdb2gmx -ignh`) read it directly.
[Details](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/hydrogen-handling).
