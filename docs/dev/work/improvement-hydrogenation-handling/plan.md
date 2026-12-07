# Hydrogen handling: protonation and hydrogen switches, residue-contiguous PDB output — plan

Status: **approved** 2026-12-04 (decision round 1); round 2 (Q11–Q14) 2026-12-04 added steps 3–4 (editor moved to step 5). Live progress: [`status.md`](status.md).
Epic: OP#459 ([PEP-EDIT](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/459), closed; steps and follow-ups are its children and relations).
Scope: pypept-api (`app/services/pypept_service.py`, `app/lib/molecules.py`, a new hydrogen/output
helper module, `app/api/pypept.py`, tests) + `/home/nche/projects/pp-editor/frontend` (switches in the
editor, step 5) + `/home/nche/projects/pypept-db` (TRP atom names, step 4, Q11; H-name alignment stays in pypept-api, Q4).

Problem: protonation (Dimorphite-DL at the chosen pH) changes the molecule's formal charges and hydrogen
count. Some users want it, others want the neutral molecule. Some users also want the 3D output with
hydrogens and others without. The backend already has query parameters for both choices, but the
editor hard-codes them (protonated, with hydrogens), so users cannot switch. In the PDB output, all
hydrogens come after the last residue instead of inside their own residue. Each residue therefore
appears twice in the `ATOM` records, which breaks tools that read residues one after the other, such as
MD preparation tools (`pdb2gmx`, `tleap`). Hydrogen atom names are also misaligned in columns 13–16.

### Decisions

| # | Topic | Decision |
|---|---|---|
| Q1 | H placement inside a residue | **After all heavy atoms of the residue** (wwPDB style: `N CA C O … OXT`, then `H HA HB2 …`). Asked 2026-12-04. |
| Q2 | Heavy-atom order inside a residue | **PDB order `N, CA, C, O`, side chain, `OXT`**, but only for the atoms that carry those names: not every monomer is an amino acid, and non-canonical monomers and caps use generic names (`C1 N2 C3…`, finding #14). The other heavy atoms keep the monomer order. Asked 2026-12-04. |
| Q3 | What gets reordered | **The whole molecule**: PDB, SDF, XYZ, MOL2, PDBQT and mmCIF share one atom order. Asked 2026-12-04. |
| Q4 | Where to fix the H name alignment | **Post-pass in pypept-api**; no pypeptdb change. Asked 2026-12-04. |
| Q5 | API defaults for `is_protonated` | **`true` on every 2D/3D endpoint** (today `false` on `generate_3d_from_template`, `generate_3d` and the 2D depiction). Asked 2026-12-04. |
| Q6 | Scope of the editor's Protonation switch | **Global**: 2D depiction, 1D exports (SMILES, InChI…) and 3D. Asked 2026-12-04. |
| Q7 | Kind of the editor's Hydrogens switch | **Generation parameter** (`no_hydrogens`): toggling it marks the 3D as stale and the next run uses it. Asked 2026-12-04. |
| Q8 | Force-field residue names (`HIE/HID/HIP`, `ASH`, `GLH`, `LYN`, `CYX`) | **Follow-up workstream**, out of scope here. Asked 2026-12-04. |
| Q9 | Legacy sync `/molecules/generate_3d` | **Included**: same ordering, naming and default as the job endpoints. Asked 2026-12-04. |
| Q10 | Duplicate H names in generic-named monomers (finding #15) | **Made unique in the pypept-api post-pass** (step 2): deterministic renaming, only where a clash exists. Asked 2026-12-04. |
| Q11 | TRP `CD1`/`CD2` swap (finding #17) | **Fix upstream in pypeptdb** (`greekify` fix table), as a new step (step 4) committed in `/home/nche/projects/pypept-db`. Asked 2026-12-04 after the MD-tool check. |
| Q12 | NH2 hydrogen numbering (finding #19) | **Fix only where every tool agrees.** Side-chain amide NH2 is `HD21/HD22` (Asn), `HE21/HE22` (Gln) in wwPDB, Amber ff14SB (tleap), GROMACS amber99sb-ildn, charmm27 and OPLS-AA: fixed generically in the pypept-api post-pass (step 3). Neutral N-terminal NH2 and neutral Lys differ between force fields: left to the force-field naming follow-up (§8). User's rule: "if same convention and the fix is generic, then ok". Asked 2026-12-04. |
| Q13 | GROMACS port names `HB1/HB2` vs wwPDB/Amber `HB2/HB3` (finding #18) | **Keep the wwPDB names; document `pdb2gmx -ignh`** on the Documentation page (step 5). Force-field-specific atom and residue names go to a dedicated follow-up workstream (§8). Asked 2026-12-04. |
| Q14 | Atom indices in reports vs the delivered atom order (step 2 consequence) | **Separate follow-up workstream** (§8): a helper or remapping so that index-based report fields match the delivered files. Asked 2026-12-04. |

---

## 1. Current state (exploration report)

Probe (2026-12-04, `development` `d12b1d7`): `generate_conformer(biln="K-D-C-H", no_hydrogens=False,
is_protonated=True|False)`, then `Chem.MolToPDBBlock`.

### 1.1 Call graph

| Endpoint | Route → service | Used by editor |
|---|---|---|
| `GET /api/core/molecules/depiction/2d` | `generate_peptide_2d_depiction` → `generate_2d_depiction` → `handle_protonation` (`app/lib/molecules.py`) | yes, `is_protonated: true` hard-coded |
| `POST /api/core/molecules/generate_3d` (sync, legacy) | `generate_3d` → `generate_pdb` → pypeptdb `Conformer.generate_conformer` | no |
| `POST /api/core/molecules/generate_conformer` (job) | route → Celery `generate_conformer_task` → `generate_conformer` | yes |
| `POST /api/core/molecules/generate_3d_from_template` (job) | route → Celery template task → `generate_conformer_from_template` | yes |

All 3D paths: `get_molecule` → (if `is_protonated`) `protonate_romol_for_ph` → `Chem.AddHs` →
pypeptdb `Conformer.fix_hydrogen_atom_names` → embedding → (if `no_hydrogens`) `Chem.RemoveHs` →
`setup_molecular_properties` (PDB, XYZ, SDF3D from the mol; MOL2, PDBQT, MMCIF from the PDB through Open
Babel).

### 1.2 Findings

1. **The switches already exist in the API** as query parameters `is_protonated`, `ph_value` and
   `no_hydrogens` on all three 3D endpoints (and `is_protonated`, `ph_value` on the 2D depiction).
2. **The defaults disagree.** `is_protonated`: `true` on `generate_conformer`, `false` on
   `generate_3d_from_template`, `generate_3d` and the 2D depiction. `no_hydrogens`: `true` on every
   endpoint. Service defaults: `generate_conformer` and `generate_conformer_from_template` are
   `is_protonated=True, no_hydrogens=True`; `generate_pdb` is `False, False`.
3. **The editor hard-codes them.** `frontend/src/hooks/useGenerate3D.js` (`effectiveParams`) and
   `PeptideEditorMain.jsx` `triggerGenerate` send `no_hydrogens: false, is_protonated: true`;
   `PeptideEditorMain.jsx` `loadData` (2D) sends `is_protonated: true`. Only the pH is user-controlled
   (slider in `BilnEditorInterface.jsx`, persisted in localStorage, restored from a resumed job, part of
   the "3D is stale" check through `lastGenRef`).
4. **Protonation** (`protonate_romol_for_ph`): Dimorphite-DL on the canonical SMILES of the heavy-atom
   skeleton, mapped back by substructure match, so heavy-atom indices and PDB info are kept. On failure
   it falls back to the neutral molecule with only a log warning: the user is not told.
5. **Bug:** in `generate_conformer_from_template`, when protonation fails, `protonated_smiles` is unbound
   and the following `logger.info(f"Protonated SMILES: {protonated_smiles}")` raises
   `UnboundLocalError`, so the job fails instead of falling back.
6. The protonation + `AddHs` + `fix_hydrogen_atom_names` block is copied three times
   (`generate_pdb`, `generate_conformer`, `generate_conformer_from_template`).
7. **Hydrogens are always added for embedding** (ETKDG needs them). `no_hydrogens` only removes them
   from the result. So the "hydrogens" switch is an output switch; it never changes the geometry.
8. **PDB atom order: hydrogens after all residues.** `Chem.AddHs` appends the H atoms at the end of the
   atom list, and `MolToPDBBlock` writes atoms in index order. Probe: atoms 1–34 are the heavy atoms of
   LYS 1…HIS 4; atoms 35–65 are the hydrogens, starting again at LYS 1. Every residue appears twice.
9. **Heavy-atom order inside a residue follows the monomer SMILES**, not the PDB order. Probe: LYS
   `C, O, CA, N, CB…`; HIS `N, CA, CB, CG, CD2, NE2, CE1, ND1, C, O, OXT`. The PDB order is
   `N, CA, C, O`, side chain, `OXT`, then hydrogens.
10. **H atom names are right-justified** by pypeptdb `fix_hydrogen_atom_names` (`f"{name:>4}"`):
    `"  HA"`, `"   H"`, `"  H1"`. The PDB convention puts a name with a one-letter element in
    columns 14–16: `" HA "`, `" H  "`, `" H1 "`. Three-letter names (`" HB2"`) are correct by accident,
    and four-letter names (`"HD21"`) are correct. Heavy-atom names (`" CA "`) are correct.
11. **H names follow the protonation state:** N-terminal NH3+ gives `H1 H2 H3`; neutral NH2 gives
    `H2 H3` (pypeptdb numbering); neutral Lys gives `HZ2 HZ3`; neutral Asp gives `HD2`; neutral
    C-terminus gives `HXT`. Residue names never change (`HIS`, `LYS`, `ASP`): no force-field names such as
    `HIE/HID/HIP`, `ASH`, `GLH`, `LYN`.
12. **Formal charges** of the protonated form are written in the PDB charge columns (`N1+`, `O1-`) and
    the SDF `M  CHG` lines. They stay when `no_hydrogens` removes the hydrogens.
13. **Atom indices are not part of the output contract.** The editor addresses residues by chain,
    resnum and icode plus atom names (`utils/templateFit.js`, `hooks/useMolstarSelection.js`). The
    `template_fit` and `ss_quality` reports are computed before `RemoveHs`/`setup_molecular_properties`
    and expose atom names, not indices. Renumbering atoms just before `setup_molecular_properties`
    reorders every output format consistently.
14. **Not every monomer has backbone atom names.** Monomer library (`public_monomers_2026-09-16_v4.sdf`,
    330 entries): 233 `aa` (20 natural, 213 non-natural), 77 `cap`, 20 `other` (β-amino acids,
    aminobenzoic acids, statines…). Probe: canonical and D-amino acids get PDB names (`N CA CB … C O`);
    `NMebAla`, `App`, `Sta_3xi4xi`, `NMe2Abz` and caps such as `Cbz` and `OEt` get generic names
    (`C1 N2 C3 …`, H names derived from them: `H11 H12 H13`, `H6`). `ACE` has `C1 C O`; the `NH2` cap has
    `N H2 H3`. A library scan found 60 probed residues without `N/CA/C` names.
15. **Duplicate H names inside a residue** for 7 library monomers: `deamino_Phg_35diMe` (`H11`),
    `Sta_3xi4xi` (`H12`), `Sta_3S4S` (`H12`), `NMe2Abz` (`H11`), `NMe24Abz` (`H12`), `NMe4Abz` (`H11`),
    `deamino_nTyr_Me` (`H11`). Cause: pypeptdb builds `"H" + heavy name without its element + counter`,
    so C1 with three H (`H11 H12 H13`) clashes with C11 or C12 carrying one H (`H11`/`H12`). MD tools
    reject duplicate atom names in a residue. Scan script: [`probe_atom_names.py`](probe_atom_names.py)
    (37 entries, mostly C-terminal caps, failed to build alone and were skipped).
16. **MD-tool check** (2026-12-04, after step 2; script [`probe_md_tools.py`](probe_md_tools.py); tleap
    from conda env `ambertools` with ff14SB, `gmx pdb2gmx` 2025.3 from `molecular-dynamics` with
    amber99sb-ildn). Before step 2 the layout was unusable: on K-D-E-H-R-W, pdb2gmx read 12 residues
    instead of 6 and stopped on "Incomplete ring in HIS4"; tleap split the residues and added 47 heavy
    atoms. After step 2 both tools read 6 residues and the termini. The remaining failures are
    findings #17–#19; with no H, pdb2gmx writes a topology.
17. **TRP `CD1`/`CD2` are swapped** in every output (heavy-atom names, so with or without H): `NE1` is
    bonded to the atom named `CD2`, and `CD1` to `CE2`. Cause: pypeptdb `core/sequence.py` `greekify`
    `fix_aa["W"]` maps `"CD1": "CD2", "CD2": "CD1"` (also applied to `dW`). The H on that carbon is
    named `HD2` instead of `HD1`. tleap fails on the ring (the CONECT bonds give Amber types `NA-CB`,
    `CW-CN`). pdb2gmx with no H (or `-ignh`) accepts it and bonds the ring by name, so the Trp
    topology is silently wrong. The other 19 natural residues have correct heavy-atom names (tleap on
    all 20 with no H: every error involves the Trp-only types `C*`, `CW`, `CN`, `NA`).
18. **GROMACS ports use other H names**: amber99sb-ildn in GROMACS names methylene H `HB1/HB2` and
    neutral Lys `HZ1/HZ2`; wwPDB and Amber ff14SB (tleap) use `HB2/HB3` and (LYN) `HZ2/HZ3`. Our output
    follows wwPDB, which tleap accepts; pdb2gmx stops on `HB3` unless `-ignh`.
19. **NH2 numbering** from pypeptdb `fix_hydrogen_atom_names`: two H on one heavy atom are numbered 2, 3
    (correct for CH2). For a side-chain amide NH2 every tool expects 1, 2: Asn `HD21/HD22`, Gln
    `HE21/HE22` (we write `HD22/HD23`, `HE22/HE23`; tleap creates `HD23`/`HE23` as new atoms). Neutral
    N-terminal NH2 (`H2 H3`) has no common convention (Amber has only NH3+ `H1 H2 H3`; CCD uses `H H2`).

## 2. Target design

### 2.1 Backend helpers (new module `app/lib/hydrogens.py`)

- `prepare_hydrogens(rd_mol, *, is_protonated, ph_value, add_hs=True, progress_callback=None)
  -> (Mol, warnings)`: one copy of the protonation + `AddHs` + `fix_hydrogen_atom_names` block for the
  three 3D paths (finding #6). A protonation failure returns the neutral molecule and a warning
  (`protonation_failed`, with the error) that goes into the job report and embed log (finding #4). The
  template-path `UnboundLocalError` disappears (finding #5). `generate_pdb` hands the molecule to
  pypeptdb `Conformer.generate_conformer`, which adds its own hydrogens: it calls the helper with
  `add_hs=False` (step 1 checks this).
- `order_atoms_by_residue(mol) -> Mol`: `Chem.RenumberAtoms` so that each residue's atoms are one
  contiguous block. Residue order: first appearance of the residue's heavy atoms in the current atom
  order (keeps the chain and sequence order the molecule was built in, including insertion codes).
  Inside a residue (Q1, Q2):
  1. heavy atoms named `N`, `CA`, `C`, `O` (in that order, those present);
  2. the other heavy atoms in their current (monomer) order, except `OXT`;
  3. `OXT`;
  4. hydrogens, in the order of their heavy atom in 1–3 (stable for several H on one heavy atom).
  A residue whose atoms carry generic names (finding #14) only gets steps 2 and 4, so its monomer order
  is kept. A hydrogen belongs to the residue of its heavy neighbour. Atoms without PDB residue info stay
  at the end in their current order (fallback, logged). Coordinates, bonds, PDB info, formal charges and
  atom/molecule properties follow the renumbering.
- `normalize_pdb_atom_names(mol)`: PDB columns 13–16 (finding #10, Q4). An element of one letter with a
  name of up to 3 characters is written `" " + name` left-justified in 4 columns (`" H  "`, `" HA "`,
  `" HB2"`); 4-character names are written as is (`"HD21"`); two-letter elements (`FE`, `CL`, `BR`) start
  in column 13. Applies to every atom; heavy-atom names already follow the rule.
- `dedupe_atom_names(mol) -> list[warning]`: within each residue, a name used twice is renamed
  deterministically (Q10, finding #15): the first atom keeps it, the next ones get the first free name
  among the same prefix with a higher counter (e.g. `H11` → `H14`), falling back to a free `H` + number;
  names stay within 4 characters. Each rename is returned as a note for the log (not an error).
- `finalize_output_mol(mol, *, no_hydrogens) -> Mol`: `RemoveHs` when asked, then
  `order_atoms_by_residue`, `dedupe_atom_names` and `normalize_pdb_atom_names`. Every 3D path (the two
  job paths and `generate_pdb`, Q9) calls it just before `setup_molecular_properties` /
  `MolToPDBBlock`, so all formats share the order (Q3, finding #13).

### 2.2 API

Keep the parameter names (`is_protonated`, `ph_value`, `no_hydrogens`). `is_protonated` defaults to
`true` on the 2D depiction, `generate_3d`, `generate_conformer` and `generate_3d_from_template`, in the
routes, the Celery tasks and the service signatures (Q5). Document the three parameters in each route
docstring. A protonation failure is reported in the job report (`warnings`) and embed log.

### 2.3 Editor (pp-editor frontend)

- A **Protonation** switch next to the pH slider in `BilnEditorInterface.jsx`; the slider is disabled
  when it is off. It drives the 2D request (`loadData`, so the 1D exports follow, Q6) and the 3D
  requests (`triggerGenerate`, `useGenerate3D.js` `effectiveParams`).
- A **Hydrogens** switch for the 3D output (`no_hydrogens = !hydrogens`), a generation parameter (Q7).
- Both are persisted in localStorage like the pH, included in the "3D is stale" check
  (`lastGenRef` / `lastGeneratedInputs`), and restored from a resumed job's query parameters (like
  `ph_value` today).
- Documentation page: "Protonation (pH)" section (switch, neutral form) and the 3D export section
  (hydrogens switch, residue-contiguous PDB).

## 3. Steps

Each step is one session and one reviewable PR. It is self-contained and leaves the tests green.

| # | Repo | Title | Content | Behaviour change |
|---|---|---|---|---|
| 1 | pypept-api | Shared hydrogen preparation, defaults | `prepare_hydrogens` (§2.1) in the three 3D paths; `protonation_failed` warning in the job report and embed log; fixes the template-path `UnboundLocalError` (finding #5); `is_protonated` default `true` everywhere (§2.2, Q5); route docstrings | bug fix; warning on protonation failure; template job, legacy `generate_3d` and 2D depiction protonate by default |
| 2 | pypept-api | Residue-contiguous output | `order_atoms_by_residue`, `dedupe_atom_names`, `normalize_pdb_atom_names`, `finalize_output_mol` (§2.1) in the three 3D paths (Q1–Q4, Q9, Q10) | atom order and H names in PDB/SDF/XYZ/MOL2/PDBQT/MMCIF |
| 3 | pypept-api | Amide NH2 hydrogen names | In the output post-pass (`finalize_output_mol`): the two H of a side-chain amide NH2 (N bonded to a carbonyl carbon, Greek-letter name such as `ND2`/`NE2`) are numbered 1, 2 (`HD21/HD22`, `HE21/HE22`), generically, not only for ASN/GLN (Q12, finding #19); MD-tool check | H names of side-chain amides |
| 4 | pypeptdb (`/home/nche/projects/pypept-db`) | TRP `CD1`/`CD2` | Fix `greekify` `fix_aa["W"]` (also used for `dW`) so that `NE1` bonds `CD1` and `CD2` bonds `CE2` (Q11, finding #17); pypeptdb test; update the venv's editable checkout; pypept-api suite; MD-tool check | heavy-atom names of TRP / D-TRP (and the H on `CD1`) |
| 5 | pp-editor frontend | Editor switches | Protonation and Hydrogens switches, stale check, resume (§2.3, Q6, Q7); `protonation_failed` notice label; Documentation page: protonation, hydrogens switch, residue blocks, `pdb2gmx -ignh` (Q13) | new UI controls; requests follow the user's choice |

## 4. Test plan

- Step 1: unit tests for `prepare_hydrogens`: protonated vs neutral (formal charges, H count), forced
  protonation failure → neutral molecule + warning; template job with a forced protonation failure
  delivers a conformer (regression for finding #5); route tests that the query parameters reach the
  task payload with the agreed defaults.
- Step 2: unit tests for `order_atoms_by_residue` on a small peptide with and without H: each
  `(chain, resnum, icode)` forms one block in the PDB; heavy-atom order `N CA C O … OXT` then H (Q1,
  Q2); coordinates per (residue, atom name) unchanged (same geometry); bonds and formal charges kept;
  a generic-named monomer (e.g. `NMebAla`) and a cap (`ac`, `am`) keep their monomer order; a two-chain /
  disulfide peptide keeps its bonds. `dedupe_atom_names` on `Sta_3xi4xi` / `NMe2Abz` (no duplicate left,
  only clashing atoms renamed). `normalize_pdb_atom_names` for `H`, `HA`, `HB2`, `HD21`, `H1`, `OXT`.
  Re-run [`probe_atom_names.py`](probe_atom_names.py) through `finalize_output_mol`: 0 duplicates.
- Step 3: unit test on Asn/Gln (and a non-canonical side-chain amide if the library has one): `HD21/HD22`,
  `HE21/HE22`; CH2 names and the neutral N-terminus unchanged. [`probe_md_tools.py`](probe_md_tools.py):
  tleap no longer creates `HD23`/`HE23`.
- Step 4: pypeptdb test that TRP `NE1` is bonded to `CD1` and `CD2` to `CE2` (L and D); pypept-api suite;
  [`probe_md_tools.py`](probe_md_tools.py): tleap builds K-D-E-H-R-W and the 20-residue peptide with H.
- Step 5: frontend unit tests (vitest) for the request parameters and the stale check; `npm run lint`.

## 5. Acceptance criteria

- The PDB of a protonated peptide with hydrogens lists every residue as one contiguous block.
- An external parser that reads residues in sequence (Biopython `PDBParser`, `pdb2gmx`, `tleap`) reads the
  expected number of residues with no duplicates (met after step 2, finding #16).
- After step 4: tleap (ff14SB) writes a topology for the protonated 20-residue peptide with H, and
  `pdb2gmx -ignh` (amber99sb-ildn) writes one too ([`probe_md_tools.py`](probe_md_tools.py)).
- With protonation off, the output has no formal charges and carries the hydrogens of the neutral form.
- With hydrogens off, the output has no H atoms (formal charges stay if protonation is on, finding #12).
- Full test suite: 633 tests, only the 2 known stereo failures (plus the new tests).

## 6. Risks

- Renumbering after embedding changes the atom order of every 3D format. A client that relied on the
  old SDF order (for example, matching 2D and 3D atom indices) would break. Finding #13 found none in the
  editor.
- Non-canonical monomers: atoms without PDB residue info, or residue info shared by two monomers,
  need a fallback (keep the original order for those atoms). Q2 limits the PDB reordering to atoms that
  carry backbone names (finding #14).
- Renaming duplicate H names (Q10) changes names that a user may already use in downstream scripts for
  those 7 monomers.
- Changing API defaults (Q5) changes results for API clients that rely on the current defaults.

## 7. Open questions

None open. Decision round 1 (Q1–Q10) answered 2026-12-04; round 2 (Q11–Q14) answered 2026-12-04 after the
MD-tool check (finding #16).

## 8. Follow-ups (dedicated workstreams, out of scope here)

- **Force-field naming conventions** (OP#465) (Q8, Q13, rest of Q12): an opt-in naming flavour for the 3D output
  (Amber/tleap, GROMACS ports, CHARMM). It covers residue names for protonation states (`HIE/HID/HIP`,
  `ASH`, `GLH`, `LYN`, `CYX`), H names that differ by force field (`HB1/HB2` vs `HB2/HB3`, neutral Lys,
  neutral N-terminal NH2, CHARMM `HN`/`HT1-3`) and the neutral C-terminus (`HXT`). Evidence: findings
  #11, #16, #18, #19 and [`probe_md_tools.py`](probe_md_tools.py).
- **Atom indices in reports** (OP#466) (Q14): index-based fields computed before `finalize_output_mol`
  (`result_ref.validation` checks' `atoms`, embed-log entries) use the internal numbering, not the
  delivered order. Add a helper or remap them (for example, `finalize_output_mol` returns the old → new
  index map).
