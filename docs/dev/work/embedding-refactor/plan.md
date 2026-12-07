# 3D embedding refactor — implementation plan

Status: **approved** (decision rounds 1–3 applied). Live progress: [`status.md`](status.md).
Epic: OP#417 ([PEP-EDIT](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/417), closed; steps and follow-ups are its children and relations).
Scope: `pypept-api` backend (this repo) and `pp-editor/frontend`.
Context: written after a read-only exploration of both repositories and a few RDKit probes
(probe scripts kept out of the repo; results reproduced in §1.6).

### Decisions taken (round 1)

| # | Topic | Decision |
|---|---|---|
| Q1 | Edited residues | Inferred server-side only (§4.2); no explicit list from the frontend. |
| Q2 | Validation library | stdlib `dataclasses` + an in-house JSON-schema helper; no new dependency. |
| Q3 | The 3 parameters that never reached RDKit | Defaults keep the values in effect today, but the parameters become **really applicable**: any value set explicitly by a client is applied (§3.2, §3.3). |
| Q4 | Unmapped regions | Tails are rebuilt in mode A as one-sided windows. Mode B is used when a whole chain is unmapped or when more than `max_rebuild_fraction` (0.6) must be rebuilt. |
| Q5 | C-side boundary | Keep N, CA, plus Pro CD or the N-methyl carbon. |
| Q6 | Fragment failure in mode A | Default: **fail the job, with the log**. `fallback_global` and `warn` are available to the user (`template.on_fragment_failure`). |
| Q7 | New crosslink absent from the template | **Fail** with an explicit message. |
| Q9 | RDKit | API venv `/home/nche/.virtualenvs/pypept-api` runs RDKit **2025.09.1** (Python 3.10.12). The `pypept-db` venv runs 2024.09.5. Pin `rdkit>=2025.09` in this repo (§10). |

### Decisions taken (round 2, plan approved)

| # | Topic | Decision |
|---|---|---|
| Q8 | Threads for fragment `EmbedMultipleConfs` | `num_threads` default for mode A fragments = **half of the available CPU cores** (`max(1, os.cpu_count() // 2)`), resolved at run time and stored in the resolved options. Modes B and C are unchanged (1 thread). |
| Q10 | `POST …/embedding_options/validate` | Implemented (PR 5): the same resolver as job creation, so the frontend can show resolved values and `sources` live. |
| Q11 | Legacy code | `assign_chirality_geometric` is **removed** in PR 14. It is imported by `pypept_service` but never called, and nothing else in the backend, tests or frontend references it. The sync `/generate_3d` path (external `pypeptdb`) stays out of scope. |
| Q12 | Frontend form rendering | **In-house renderer** reusing the app's RHF + compact MUI + `FieldLabel` tooltip pattern. `@rjsf/mui` is not adopted (§9.2). Options open in a dialog from a gear button next to Generate 3D; the log has its own dialog. |
| Q13 | Benchmark templates | Both synthetic self-templates **and** real PDB entries. The first real case is **8FLQ chain P** (PTH 1–34, `SVSEIQLMHNLGKHLNSMERVEWLRKKLQDVHNF`), reported as very slow or failing with the current code (§13). |
| Q14 | Acceptance targets | Accepted as written in §13. |
| Q15 | `pypept-db` RDKit floor | Safe to raise to `rdkit>=2025.09`. Its tests (`tests/{conformer,converter,molecule,sequence}_Test.py`, at the same commit `dc9b616` as the copy in the API venv) give identical results under 2024.09.5 and 2025.09.1: 12 passed, and the same 2 tests failing on both, so those failures predate the upgrade. The API venv already runs `pypeptdb` on 2025.09.1. The change goes into a separate one-line PR in the `pypept-db` repo (PR 1b). |

### Decision taken (round 3)

| # | Topic | Decision |
|---|---|---|
| Q16 | No-template default timeout | **Size-aware**, as in mode B: `clamp(0.2 s × n_atoms, 30, 300)` s (finding §1.3 #18). This deliberately changes the no-template behaviour for large peptides; small peptides keep ~30–50 s. It is implemented in PR 6 together with mode B's size-aware timeout (same mechanism). A client that sends an explicit `timeout` / `embedding.timeout_s` keeps it. Prerequisite (PR 5): the endpoints and tasks stop injecting `{"timeout": 50}` when the client sends no `embed_params`. |

### Decision taken during implementation (PR 7b)

| # | Topic | Decision |
|---|---|---|
| Q17 | Residue identity for local rebuild | **Chemistry, not names.** PEP-EDIT monomers carry PDB residue and atom names that often differ from the Chemical Component Dictionary, or reuse CCD codes of other compounds (library D-Phe is `DBL`, CCD `DPN`; 213 of 233 library amino-acid names exist in the CCD table, mostly for other compounds). A residue is kept only when its heavy-atom graph (element + connectivity) matches the template residue's exactly **and** the template geometry agrees with every designed stereocentre and with the planarity of its 3-neighbour centres. Names only break ties between symmetric matches and label reports. Non-amino-acid monomers are kept on the same condition, and every cut is made at the link atom between residues (Q5 generalised). Asked by the user on 2026-11-17. |

### Decisions taken during implementation (PR 8, 2026-11-17)

| # | Topic | Decision |
|---|---|---|
| Q18 | Hydrogens before PR 9 | Mode A adds hydrogens with `AddHs(addCoords=True)` on the grafted heavy structure, **without minimisation**, so the output has the same atoms and names as mode B. Minimisation stays in PR 9. |
| Q19 | Opt-in trigger | Mode A runs only when the client sends `embedding_options.template.template_mode = "local_rebuild"` **explicitly** (option source `user`; `embedding_options_service.template_job_mode`). The field's schema default is already `local_rebuild`, so the default value alone does not switch mode. Plan routing (rebuild fraction, unmapped chain) falls back to mode B, logged. |
| Q20 | `on_fragment_failure` in PR 8 | `fail` (`FragmentRebuildError`) and `fallback_global` (mode B once, logged; B never falls back to A in the same job) are implemented. `warn` needs PR 9 validation; until then a fragment without any conformer cannot give a structure, so `warn` behaves like `fail`. |

### Decisions taken during implementation (PR 9, 2026-11-17)

| # | Topic | Decision |
|---|---|---|
| Q21 | B → A fallback trigger | A failed mode B job runs mode A once **only when the client sends `template.fallback_to_local_rebuild = true` explicitly** (option source `user`; `embedding_options_service.local_rebuild_fallback_requested`), like Q19. The schema default (`true`) alone does nothing; the log then gets a `fallback_skipped` notice. Asked by the user: mode choice comes from the client. Idea for PR 13: default to mode B below N residues and mode A above, with an automatic switch exposed as a UI setting. |
| Q22 | Restraint force constant | `minimization.restraint_force_constant` default **1000** kcal/mol/Å² (was 100). With 100 the kept atoms of 8FLQ moved up to 0.34–0.39 Å for a 0.3 Å tolerance; with 1000, 0.30–0.31 Å at the same speed and with the same clash results. |
| — | `warn` outcome | Failed checks go to `result_ref.validation` and the warnings to `result_ref.warnings` (the job document schema is unchanged). |

### Decision taken during implementation (PR 10, 2026-11-17)

| # | Topic | Decision |
|---|---|---|
| Q23 | pp-editor branch for PRs 10–12 | Commit on pp-editor's existing `improvement/conformer-generation-for-longer-peptides` (= `development` `a0201dd` + docs `d3b1195`) rather than a new branch; mirror each PR head to `improvement/embedding-pr<N>-<slug>`. Asked by the user before PR 10. |

### Decisions taken during implementation (PR 12, 2026-11-19)

| # | Topic | Decision |
|---|---|---|
| Q24 | Pre-flight conflicts in the mapping summary | Only `geometry` conflicts and cis bonds that will be forced trans raise the summary badge (warning), and only when the plan routes to mode B. `hbond` and `bond_length` conflicts are listed as expected with an experimental template (collapsed, "Show"). In mode A every pre-flight item is informational. Asked by the user: PTH chain P alone gives 23 conflicts (9 H-bond, 13 bond length, 1 geometry of 0.054 Å). |
| Q25 | Per-residue plan markers in mode B | Markers on the template cells only when the plan's `mode` is `local_rebuild`. In mode B the popover says what local rebuild would do (counts) and the cells keep their look. Asked by the user. |

### Decisions taken during implementation (PR 13, 2026-11-19/20)

| # | Topic | Decision |
|---|---|---|
| Q26 | Default template mode | **Plain `local_rebuild`** for every peptide length (no length-based switch, Q21's idea dropped): `ENDPOINT_MODES["generate_3d_from_template"] = "local_rebuild"`, and `template_job_mode` follows `template.template_mode` (Q19's explicit-only rule removed). Mode B runs on `template_mode = "global_restrained"` or by plan routing. Asked by the user after the first "after" run: A was 5–25× faster than B on 40-mers and 8FLQ, with a kept-heavy RMSD of 0.2 Å vs 2 Å. Also asked: `template.on_fragment_failure` stays `fail` (no automatic A → B) and `fallback_to_local_rebuild` stays explicit-only (Q21). |
| Q27 | Mode A fragment timeouts | A fragment call that returns no conformer (in practice a timeout, after which RDKit drops every conformer of the call) is retried with **half as many conformers** (notice `fragment_conformers_reduced`), and mode A uses the **size-aware** per-call timeout instead of 10 s. Asked by the user: 24/84 runs failed on 3 timeouts in a row. |
| Q28 | Non-planar tertiary amide | A non-planar ω on a tertiary amide (N-methyl, X–Pro) is a validation **warning** (`non_planar_tertiary_amide`), not an error; secondary amides keep the error. Asked by the user: an N-methyl residue on a helical NH backbone strains the preceding amide to ω ≈ 148°, which failed 3/28 hard runs. |

### Decisions taken at close (PR 14, 2026-11-20)

| # | Topic | Decision |
|---|---|---|
| Q29 | PR 1b (`pypept-db` RDKit floor) | **Dropped.** Never started; Q15 found the current pypept-db pins safe with RDKit 2025.09. The workstream closes without it. Asked by the user. |
| Q30 | Branches at close | **Left local.** Nothing is pushed or merged; the branches to merge are listed in `status.md` (*Repository and branches*). Asked by the user. |

### Related unmerged branches (found during implementation)

| Branch | Content | How this plan handles it |
|---|---|---|
| api `feature/add-mapping-for-embed-params-from-client` (6fb9af9), front `feature/add-embed-params-capabilities` | An earlier, partial take on part E. <br>• Endpoint `GET /molecules/conformer_capabilities`. <br>• camelCase aliases (`useRandomCoords`, …). <br>• `method` as a string. <br>• Client-provided `mapping_ratios` / `num_confs`. <br>• `resolved_params` on the job. <br>• It applies the declared defaults (`num_threads=4`, …), which would change no-template behaviour. | **Superseded** by §3/§8. The legacy adapter (§3.2) also accepts that branch's payload keys: camelCase aliases, `mapping_ratios` → `attempt_schedule`, `num_confs`. A client built on it therefore keeps working. `conformer_capabilities` can be kept as an alias of the schema endpoint if the frontend branch is revived. |
| api `origin/feature/add-sse`, front `feature/add-sse` | Real-time job progress via Server-Sent Events backed by Redis Streams (`app/services/redis_client.py`, task changes, `docs/sse-deployment-and-integration.md`). | Not merged; production still polls Mongo. All progress and log events go through one sink interface (`ProgressSink` / `EmbedLog` sink, §7.2), so the SSE publisher can be plugged in without touching the embedding code. Polling remains the baseline (§9). |

Progress, delivery notes, deviations from this plan and the next step are tracked in
[`status.md`](status.md). This file holds the design and the decisions only.

---

## Table of contents

1. [Current state (exploration report)](#1-current-state-exploration-report)
2. [Target architecture and module layout](#2-target-architecture-and-module-layout)
3. [E — Shared embedding options](#3-e--shared-embedding-options)
4. [A — Local rebuild of edited residues (new default with template)](#4-a--local-rebuild-of-edited-residues-new-default-with-template)
5. [B — Improved global restrained embedding](#5-b--improved-global-restrained-embedding)
6. [C — No-template path](#6-c--no-template-path)
7. [D — Failure tracking and user-facing logs](#7-d--failure-tracking-and-user-facing-logs)
8. [API changes](#8-api-changes)
9. [Frontend changes (pp-editor)](#9-frontend-changes-pp-editor)
10. [RDKit version and dependencies](#10-rdkit-version-and-dependencies)
11. [Implementation order (pull requests)](#11-implementation-order-pull-requests)
12. [Test plan](#12-test-plan)
13. [Benchmark plan](#13-benchmark-plan)
14. [Risks](#14-risks)
15. [Open questions](#15-open-questions)
16. [Deviations recorded during implementation](#16-deviations-recorded-during-implementation)

---

## 1. Current state (exploration report)

### 1.1 Files involved

| Concern | File | Key symbols |
|---|---|---|
| Job endpoints | `app/api/pypept.py` | `generate_conformer` (`POST /api/core/molecules/generate_conformer`), `generate_conformer_from_template` (`POST /api/core/molecules/generate_3d_from_template`), `template_mapping_report` (`POST /api/core/molecules/template_mapping_report`), `get_conformer_job`, `list_conformer_jobs`, `cancel_conformer_job`, `delete_conformer_job(s)`, `update_conformer_job` |
| Sync (legacy) 3D | `app/api/pypept.py` → `pypept_service.generate_pdb` | `POST /api/core/molecules/generate_3d` → `pypeptdb.core.conformer.Conformer.generate_conformer` (**external package, out of scope**) |
| Celery tasks | `app/tasks/conformer_tasks.py` | `generate_conformer_task`, `generate_conformer_from_template_task`, `progress_cb` (writes `progress` into the job document), `_record_conformer_completed` |
| Job persistence | `app/services/conformer_jobs_service.py` | `create_job`, `update_job`, `get_job`, `list_jobs`, `serialize_job` (Mongo collection `conformer_jobs`, TTL on `expires_at`) |
| Orchestration | `app/services/pypept_service.py` | `generate_conformer`, `generate_conformer_from_template`, `build_template_mapping`, `template_mapping_report`, `setup_molecular_properties`, `get_molecular_properties` |
| Embedding library | `app/lib/conformer.py` | `iterative_embed`, `embed_with_iterative_coordmap`, `set_parameters`, `update_parameters`, `preset_backbone_dihedrals`, `get_backbones`, `build_slot_mapping`, `align_conformers_to_points`, `get_molecule`, `translate_fragments` |
| Template parsing | `app/services/structures.py` | `parse_pdb_file` (optional `backbone_only`), `_chains_from_pdb`, `resolve_slot_slice`, `extract_slot_backbones` (N/CA/C/O only), `_template_chirality`, `get_template_chains` |
| Protonation | `app/lib/molecules.py` | `protonate_romol_for_ph` (keeps heavy-atom order and PDB residue info) |
| Celery config | `app/config.py` | `CELERY_TASK_SOFT_TIME_LIMIT=1800`, `CELERY_TASK_TIME_LIMIT=2100` |
| Prototypes (unused in prod) | `app/lib/conformer_test.py`, `app/prototypes/map_pdbmol2res.py`, `app/prototypes/lib/pdb_template.py` | FF helpers with restraints (`set_force_field`, `minimize_with_ff`), MCS matching (`compute_mcs_match`), PDB fragment → RDKit (`load_template_fragment_as_rdkit`) |
| Tests | `tests/test_template_threading.py`, `tests/test_conformer_job_endpoints.py`, `tests/test_conformer_jobs_service.py`, `tests/test_pypept_service_stereo_consistency.py` | fake Mongo collections, Celery eager env in `conftest.py` |

Frontend (`/home/nche/projects/pp-editor/frontend`, React 18 + Vite 5 + MUI 6 + react-hook-form, Vitest):

| Concern | File |
|---|---|
| Job API client | `src/utils/conformerJobsApi.js` (`startAsyncJob`, `startConformerJob`, status/cancel helpers) |
| Generation hook | `src/hooks/useGenerate3D.js` (accepts `embed_params`/`embedParams`; **never sent by the editor today**) |
| Polling hook | `src/hooks/useConformerJob.js` (poll 500 ms queued / 250 ms running; client-side rolling log of progress messages; reads `progress.raw.mapping_ratio`) |
| Template report | `src/hooks/useTemplateMappingReport.js` (debounced 400 ms) → `ChainComponent/TemplateMappingSummary.jsx`, `TemplateSequence.jsx` |
| Generate button / routing | `src/components/peptide-editor/PeptideEditorMain.jsx` (~L1087–1154: template path when a scaffold is enabled with mappings) |
| Jobs history | `src/components/output/ConformerJobsPanel.jsx` (table), `src/components/output/JobDetailsDialog.jsx` (name/description dialog) |
| Template upload | `src/hooks/useScaffoldTemplate.js` (`backbone_only` query option) |

There is no websocket or SSE progress channel: **progress means polling the Mongo job document**. This plan
reuses that mechanism.

### 1.2 Current call graph

```text
POST /api/core/molecules/generate_conformer            (api/pypept.py)
  └─ create_job(inputs={payload, query_params})
  └─ generate_conformer_task.apply_async               (tasks/conformer_tasks.py)
       └─ pypept_service.generate_conformer(biln, constraints=ss_constraints, embed_params, progress_callback)
            ├─ update_parameters(embed_params)          # merge defaults; method is a *callable*
            ├─ get_molecule(biln) → (rd_mol, pp_mol, pp_seq)
            ├─ protonate_romol_for_ph(rd_mol)           # optional
            ├─ Chem.AddHs; Conformer.fix_hydrogen_atom_names
            ├─ [if ss_constraints]
            │    ├─ get_backbones(pp_mol, add_chirality=True)
            │    ├─ preset_backbone_dihedrals(...)      # may call EmbedMolecule(ETKDGv3, hard-coded)
            │    └─ coord_maps = {backbone atom → preset coordinates}
            ├─ set_parameters(method(), useRandomCoords, trackFailures, enforceChirality,
            │                 ignoreSmoothingFailures*, timeout, numThreads*)   (* silently ignored)
            ├─ iterative_embed(rd_mol, coord_maps, mapping_ratios=[(1.0,10),(0.9,10),(0.8,20),(0.5,50)])
            │    ├─ no coord map : 90 × EmbedMolecule(new random seed)
            │    └─ coord map    : per (ratio, n): random subset of anchors → SetCoordMap → EmbedMolecule
            │       (ticker thread emits progress every 1 s while an attempt runs)
            ├─ translate_fragments (multi-fragment)
            ├─ RemoveHs (optional); setup_molecular_properties → PDB/SDF3D/XYZ/MOL2/... props
            └─ return (success, rd_mol)
       └─ update_job(result_ref={"properties": props}) | update_job(state="failed")

POST /api/core/molecules/generate_3d_from_template
  └─ generate_conformer_from_template_task
       └─ pypept_service.generate_conformer_from_template(biln, template_id, scaffold_mappings, embed_params)
            ├─ update_parameters; get_molecule; protonate; AddHs
            ├─ build_template_mapping(pp_mol, template_id, scaffold_mappings)
            │    ├─ get_template_chains(template_id) → pdb_text, chains
            │    ├─ get_mappings / assign_mapping_chains / get_backbones / set_offset_backbones
            │    ├─ resolve_slot_slice → extract_slot_backbones (N, CA, C, O per slot, validated)
            │    └─ build_slot_mapping → AtomMapping(position_map, ref_points) + per-position report
            ├─ set_parameters(..., useBasicKnowledge*, bounds=custom_bounds)
            ├─ embed_with_iterative_coordmap(rd_mol, coord_maps, mapping_ratios=same 90-attempt schedule)
            │   (or iterative_embed without coord map if every slot is masked/unresolved)
            ├─ align_conformers_to_points(rd_mol, ref_points)    # superpose on template frame
            └─ RemoveHs; setup_molecular_properties

POST /api/core/molecules/template_mapping_report  → build_template_mapping (dry run, no embedding)
```

### 1.3 Findings that matter for the refactor

1. **Some declared options never reach RDKit.**
   - `set_parameters` only applies `method`, `randomSeed`, `useRandomCoords`, `enforceChirality`,
     `verbose`, `trackFailures`, `timeout`, `cmap` and `bounds`.
   - Both services also pass `ignoreSmoothingFailures`, `numThreads` and `useBasicKnowledge`, but these
     are never set.
   - The values in effect today are therefore the RDKit defaults: `ignoreSmoothingFailures=False`,
     `numThreads=1`, `useBasicKnowledge=True`. The declared values (`True`, `4`, `False`) are not used.
   - The options model must reproduce the values in effect today (see §6), otherwise the no-template
     behaviour changes. Per decision Q3, the parameters still become applicable when a client sets them
     explicitly.
2. **Failure counts are never read.** `track_failures` defaults to `False` and `GetFailureCounts()` is
   never called.
3. **`maxIterations` is never set.** It stays at 0, which RDKit treats as about 10 × n_atoms restarts
   per call.
4. **Worst-case runtime exceeds the Celery limit.**
   - 90 attempts × `timeout=50 s` = 4500 s, which is more than `CELERY_TASK_SOFT_TIME_LIMIT=1800 s`.
   - Long template jobs are killed by Celery (`SoftTimeLimitExceeded` → "Unhandled exception") instead of
     failing cleanly.
5. **`timeout` is ignored on older RDKit.**
   - On RDKit < 2024.09 (verified on 2023.09.6 and 2024.03.5), `EmbedParameters` has no `timeout`
     attribute, and Boost.Python silently accepts the assignment.
   - From 2024.09 the attribute exists. Assigning an unknown attribute is still silently accepted on
     2024.09.5, and raises `AttributeError` from 2025.03.
   - The API venv runs 2025.09.1, so `timeout=50` is honoured in this deployment.
6. **One parameter object is shared and mutated.**
   - `default_params=AllChem.ETKDGv3()` is evaluated once, at import time.
   - A single `EmbedParameters` object is mutated across attempts (`SetCoordMap`, `randomSeed`).
   - `EmbedParameters` cannot be deep-copied (verified: Boost pickling is disabled), so the new factory
     must build a fresh object for every call.
7. **Seeds are not reproducible.** Each attempt draws `random.randrange` from an unseeded RNG. The seed
   only appears in progress events and is lost afterwards.
8. **`embedFragmentsSeparately` is inverted for multi-fragment molecules.** The code sets
   `embedFragmentsSeparately = not (n_fragments > 1)`, so it is False when there are several fragments.
   This is part of the current behaviour and is kept unchanged in mode C.
9. **The template path already restrains only backbone heavy atoms.** It uses N, CA, C and O and never
   restrains hydrogens, which already matches the requirement for mode B.
10. **Template coordinates in memory are backbone-only.**
    - `extract_slot_backbones` only reads N, CA, C and O.
    - Strategy A needs all heavy atoms of unchanged residues, so a full-residue extractor is required.
    - Templates may also be *stored* backbone-only (`parse_pdb_file(backbone_only=True)`, an option of
      the frontend upload).
11. **Nothing tracks which residues were edited**, in the backend or the frontend. This must be inferred
    by comparing designed and template residues: identity, chirality and backbone class (see §4.2 and Q1).
12. **`conformer.py` contains dead or broken code.**
    - `embed_from_scaffold_mappings` calls `get_backbones(template_offsets=…)`, a parameter that no longer
      exists.
    - `load_templates_from_specs`, `_set_atom_mapping_with_masks`, `update_bounds_matrix_from_templates`,
      `plot_bounds_matrix` and `specs_from_scaffold_mappings` are only used by that function or by
      prototypes.
    - The module runs demo code at import time (`scaffolds = …`, `biln = …`) and imports `click`,
      `matplotlib`, `requests` and `app.prototypes.*`.
13. **The frontend never sends `embed_params`.**
    - Every production job uses the backend default `{"use_random_coords": True, "timeout": 50}`.
    - No `method` key is ever sent, so the callable stored in the dict never has to go through JSON.
    - Backward compatibility is therefore easy.
14. **Atom metadata allows name-based template-to-design matching.**
    - `pypeptdb.correct_pdb_atoms` gives every designed atom an `AtomPDBResidueInfo`: PDB residue code,
      residue number, chain and greek atom name.
    - Protonation preserves heavy-atom order and this residue info.
    - Matching template atoms to designed atoms by name is therefore feasible, with a graph match as
      fallback.
15. **Root cause of the 8FLQ failures, part 1: the coordMap stays in the template frame.**
    Found while calibrating the benchmark, on 8FLQ chain P native, with no edit.
    - The template anchors sit around (110, 108, 154) Å, far from the box around the origin where RDKit
      draws its random starting coordinates (`useRandomCoords=True`).
    - Result: every attempt fails at `FIRST_MINIMIZATION` (~850 per call) until the 50 s timeout.
    - The same embedding with the anchors **translated to their centroid** succeeds on the first call,
      with zero counted failures and backbone RMSD 0.0 Å after realignment
      (`align_conformers_to_points`, already called by the service).
    - Self-templates generated by RDKit sit near the origin, which is why they never showed the problem.
    - Fix: centre every coordMap before embedding (hotfix PR 2b; also built into the factory callers of
      modes A and B).
16. **Root cause of the 8FLQ failures, part 2: the fixed 50 s per-call timeout is too short for large
    peptides.**
    - Even with a centred coordMap, one successful embed of the 34-mer (580 atoms with H) takes 55–70 s
      (measured under load).
    - The no-template 8FLQ run shows the same thing: the first call hit `EXCEEDED_TIMEOUT`, the second
      succeeded, for a total of ~100 s.
    - The timeout must scale with molecule size (§5 *Fail fast*). Mode C keeps 50 s (behaviour preserved).
17. **Helical H-bonds violate the default bounds (minor).**
    - In a helix, O(i)···N(i+4) is 2.76–2.91 Å, below RDKit's default 3.15 Å lower bound. 8FLQ has 61
      such anchor pairs.
    - With an exact coordMap this alone does not prevent success. Widening the bounds to contain the
      template distances (plus H(N)···O lower bound 1.6 Å) shortened the successful embed from ~69 s to
      ~53–61 s.
    - Kept as the *template-consistent bounds* step (§4.4, §5), enabled by default in modes A and B.
18. **Why 40-mers fail without a template: one attempt is longer than the 50 s per-call timeout.**
    Measured in PR 4, on an unloaded host.
    - A single ETKDG attempt takes ~15 s for the 20-mer (328 atoms) and ~38 s for the 30-mer
      (500 atoms), roughly ∝ n_atoms^2.2.
    - Extrapolated to a 40-mer (~670 atoms) that is ~70 s, more than the 50 s default. Every call is
      therefore cut by `EXCEEDED_TIMEOUT`, matching the baseline (26 of 27 40-mer runs timed out).
    - Decision Q16: mode C also uses the size-aware default timeout (PR 6).
19. **Bounds-only restraints (`restraint_mode="bounds_tolerance"`) are much less faithful than a
    coordMap** (PR 6, 8-mer template).
    - Pair distances are honoured on average: mean deviation 0.13–0.15 Å, maximum 0.6–0.9 Å for a
      ±0.3 Å tolerance. ETKDG's minimisations treat bounds as soft.
    - Distance bounds are mirror-symmetric; only CA chirality fixes local handedness. The global fold
      can partly mirror.
    - Result: backbone RMSD 1.3–1.6 Å, versus 0.0 Å with a coordMap. coordMap stays the default; the
      tolerance mode remains available for experiments.
21. **RDKit's chirality enforcement breaks long restrained embeddings** (benchmark after PR 6).
    - With `enforceChirality=True`, synthetic 30/40-mer template jobs failed every attempt on
      `CHECK_CHIRAL_CENTERS2` / `FINAL_CHIRAL_BOUNDS` until the time limit (L30 native templates: 0/6).
    - With enforcement off, the same jobs succeed (6/6, 50–156 s), but can produce a wrong stereocentre.
    - Fix (`1cb2d73`): mode B keeps enforcement off and checks each embedded structure against the
      input stereochemistry (`validate.py`). A mismatch rejects the attempt (`attempt_rejected` in the
      log) and the schedule continues (`template.reject_stereo_mismatch`, default true).
20. **Experimental templates always conflict with RDKit's default bounds on two benign kinds of pairs**
    (PR 6).
    - **Bond lengths:** RDKit gives amide C–N bonds 1.41–1.43 Å bounds, even for a clean dipeptide
      from SMILES, while experimental peptide bonds are ~1.33 Å.
    - **Backbone H-bonds:** N···O at 2.5–3.5 Å, against a 3.15 Å default lower bound.
    - The pre-flight therefore classifies conflicts as `bond_length`, `hbond` or `geometry`. Only
      `geometry` conflicts point at a real problem.
    - 8FLQ chain P: 61 raw conflicts → 3 `geometry` (largest 0.15 Å), 27 `hbond`, 31 `bond_length`.

### 1.4 What the progress event looks like today

The job document's `progress` field has this shape:

```json
{
  "stage": "embedding",
  "message": "Embedding (3/90, ratio=1.0, seed=…)",
  "raw": {
    "stage": "embedding", "mode": "coordmap | no_coordmap", "state": "starting | running | finished",
    "current": 3, "total": 90, "attempt_index": 3, "total_attempts": 90,
    "mapping_ratio": 1.0, "mapping_ratio_pct": 100,
    "anchors_used": 40, "anchors_total": 40, "anchors_kept_pct": 1.0,
    "seed": 123456, "timeout_s": 50, "elapsed_s": 2.1, "remaining_s": 47.9, "timeout_ratio": 0.04,
    "embedding_elapsed_total_s": 12.3, "success": null
  }
}
```

The frontend only reads `stage`, `message` and `raw.mapping_ratio`. All new fields will be added
alongside the existing ones; none is renamed or removed.

### 1.5 Existing response and job shapes to preserve

- Endpoints return `{status, data, meta:{timestamp}}`. Job start returns `202` with `job_id`,
  `status_url` and `cancel_url`.
- The job document holds `state`, `progress`, `result_ref.properties.{PDB,SDF3D,…}`,
  `result_ref.template_warnings`, `error` and `inputs`.

### 1.6 RDKit probes (local conda envs + the project virtualenvs)

| Version | Where | `timeout` attr | `CHECK_CHIRAL_CENTERS2` | `EXCEEDED_TIMEOUT` | unknown attr assignment | progress callback in Python |
|---|---|---|---|---|---|---|
| 2023.09.6 | conda | no | no | no | silently accepted | no |
| 2024.03.5 | conda | no | not checked | not checked | silently accepted | no |
| 2024.09.5 | `~/.virtualenvs/pypept-db` | yes | yes | no | silently accepted | no |
| 2025.03.4 | conda | yes | yes | no | `AttributeError` | no |
| **2025.09.1** | **`~/.virtualenvs/pypept-api` (production stack)** | yes | yes | **yes** | `AttributeError` | no |
| 2026.03.2 | conda | yes | yes | yes | `AttributeError` | no |

So `timeout` first appears in 2024.09 and `EXCEEDED_TIMEOUT` in 2025.09.

Failure-count semantics (verified on 2024.03.5, 2025.03.4 and **2025.09.1**, consistent with the other
versions):

- **`GetFailureCounts()` is reset at the start of every `EmbedMolecule`/`EmbedMultipleConfs` call.**
  - With the same parameter object, three identical calls each returned
    `{INITIAL_COORDS: 6, FINAL_CHIRAL_BOUNDS: 2}`.
  - A following successful call returned all zeros.
  - So the raw values are already per-call values and no subtraction is needed. A regression test will
    check this on the installed version (§12).
- For `EmbedMultipleConfs`, the counts add up over all conformers of the call.
- **A geometrically impossible coordMap is rejected without any counted cause.**
  - The call returns `-1` in about 10 ms with all counts at zero.
  - The rejection happens during bounds (triangle) smoothing, which has no failure cause of its own.
    RDKit only prints `Could not triangle bounds smooth molecule.` to stderr (seen on 2025.09.1).
  - The log records it as a synthetic cause, `BOUNDS_INCONSISTENT` (§7.2).
- **No progress callback is exposed by `rdDistGeom`** in any probed version. The existing ticker thread
  remains the live-progress mechanism.

ETKDG defaults (2026.03.2):

| Variant | Defaults |
|---|---|
| ETKDGv3 | `useRandomCoords=False`, `enforceChirality=True`, `forceTransAmides=True`, `useExpTorsionAnglePrefs=True`, `useBasicKnowledge=True`, `useSmallRingTorsions=False`, `useMacrocycleTorsions=True`, `ignoreSmoothingFailures=False`, `numThreads=1`, `pruneRmsThresh=-1`, `boxSizeMult=2.0`, `maxIterations=0`, `timeout=0` |
| srETKDGv3 | as ETKDGv3, except `useSmallRingTorsions=True` and `useMacrocycleTorsions=False` |
| ETKDGv2 | as ETKDGv3, except `useMacrocycleTorsions=False` |
| KDG | as ETKDGv2, except `useExpTorsionAnglePrefs=False` |

---

## 2. Target architecture and module layout

New package `app/lib/embedding/`. It contains only chemistry and orchestration code, with no Flask or
Mongo imports, so it can be tested without a database.

```text
app/lib/embedding/
  __init__.py
  capabilities.py      # RDKit feature detection (timeout, causes list, version) — cached
  options.py           # options dataclasses, validation, presets, JSON schema, legacy adapter, hashing
  params.py            # build_embed_params(options, ...) — the ONLY place EmbedParameters are created
  failures.py          # EmbedCallRecord, EmbedLog, cause glossary, record_embed_call(...)
  runner.py            # run_embed_call(): wraps Embed* with timing, ticker, failure capture, logging
  schedule.py          # iterative attempt schedules (legacy mapping_ratios logic, moved from conformer.py)
  template_model.py    # full-residue template extraction + template↔design atom matching
  rebuild_plan.py      # residue classification, windows, merge, boundary atoms, crosslinks (pure)
  fragments.py         # fragment Mol extraction + capping + anchor coordMap
  graft.py             # align fragment confs (AlignMol atomMap), graft, score in context
  minimize.py          # AddHs(addCoords), MMFF94/MMFF94s/UFF with position restraints
  validate.py          # stereo / omega / clash / RMSD checks
  bounds.py            # template-distance bounds matrix (B), pre-flight conflict detection
  modes/
    no_template.py        # mode C (current behaviour, parameterised)
    global_restrained.py  # mode B
    local_rebuild.py      # mode A
```

`app/lib/conformer.py` keeps the public names used by services and tests:
`get_backbones`, `build_slot_mapping`, `align_conformers_to_points`, `get_molecule`,
`preset_backbone_dihedrals`, and so on. `iterative_embed` and `embed_with_iterative_coordmap` become thin
wrappers around `embedding.schedule` and `embedding.runner`. This keeps each PR's diff small, and the
existing `tests/test_template_threading.py` keeps passing.

Service layer (`app/services/pypept_service.py`):

```python
def generate_conformer(biln, constraints=[], ..., embed_params: dict | None = None,
                       embedding_options: dict | None = None,
                       progress_callback=None, embed_log: EmbedLog | None = None) -> tuple[bool, Mol | None]

def generate_conformer_from_template(biln, template_id, scaffold_mappings, ...,
                       embed_params: dict | None = None, embedding_options: dict | None = None,
                       progress_callback=None, report: dict | None = None,
                       embed_log: EmbedLog | None = None) -> tuple[bool, Mol | None]
```

Both functions resolve the options once (`resolve_options`), pass the resolved object down, and fill
`embed_log`. The return tuple is unchanged.

### 2.1 Key signatures

```python
# capabilities.py
@dataclass(frozen=True)
class RDKitCapabilities:
    version: str
    has_timeout: bool
    failure_causes: tuple[str, ...]      # ordered names, index == GetFailureCounts() index
    has_exceeded_timeout_cause: bool
    has_progress_callback: bool          # False on all probed versions
def get_capabilities() -> RDKitCapabilities

# params.py
def build_embed_params(
    emb: EmbeddingOptions, *,
    seed: int,
    coord_map: dict[int, Point3D] | None = None,
    bounds_mat: np.ndarray | None = None,
    force_trans_amides: bool | None = None,     # resolved value when emb.force_trans_amides == "auto"
    embed_fragments_separately: bool | None = None,
) -> rdDistGeom.EmbedParameters
def params_fingerprint(emb: EmbeddingOptions, **resolved) -> str   # sha256 of canonical JSON, 12 hex chars

# runner.py
@dataclass
class EmbedCallContext:
    job_id: str | None; mode: str; iteration: int | None
    fragment_id: str | None = None; residue_range: tuple[str, str] | None = None
    anchors_used: int | None = None; anchors_total: int | None = None
    mapping_ratio: float | None = None
def run_embed_call(mol: Chem.Mol, params: rdDistGeom.EmbedParameters, *, num_confs: int,
                   ctx: EmbedCallContext, log: EmbedLog | None,
                   progress: Callable[[dict], None] | None,
                   wall_timeout_s: float | None = None) -> list[int]   # conf ids (empty on failure)

# schedule.py  (verbatim port of current loops; seeds now drawn from a seeded RNG and logged)
def run_attempt_schedule(mol, coord_maps: list[dict[int, Point3D]] | None, *,
                         options: ResolvedOptions, schedule: list[tuple[float, int]],
                         num_confs: int, ctx_base: EmbedCallContext, log, progress,
                         params_extra: dict | None = None,
                         time_budget_s: float | None = None) -> bool

# template_model.py  (as delivered in PR 7)
@dataclass
class TemplateResidue:
    chain_id: str; resid: int; icode: str; resname: str; observed: bool
    atoms: dict[str, tuple[float, float, float]]     # heavy atoms by PDB name (altloc/occupancy resolved)
    elements: dict[str, str]                         # PDB name → element (graph matching)
    chirality: str | None; break_before: bool
def extract_slot_residues(pdb_text: str, chain_id: str, slots: list[dict]) -> list[TemplateResidue]
def match_residue(design, design_atom_idx, tmpl, *, stereo_reference=None) -> AtomMatch
     # coords, method full|template_subset|design_subset|failed, unmatched atoms, geometry issues (Q17)
def match_residue_atoms(design: Chem.Mol, design_atom_idx: list[int],
                        tmpl: TemplateResidue) -> dict[int, tuple[float, float, float]]
     # element+graph match (template bonds inferred from distances), names only break ties; idx → xyz

# rebuild_plan.py  (as delivered in PR 7)
class ResidueAction(str, Enum):
    KEEP = "keep"; REBUILD_SIDECHAIN = "rebuild_sidechain"; REBUILD_FULL = "rebuild_full"; UNMAPPED = "unmapped"
@dataclass
class ChainMapping:                     # template data of one mapped BILN chain (build_template_mapping(context=))
    chain: int; template_chain_id: str; offset: int
    positions: list[dict]; slot_backbones: list[dict]; residues: list[TemplateResidue]
@dataclass
class ResidueUnit:
    chain: int; index: int; label: str; atom_indices: list[int]      # heavy atoms of the designed residue
    backbone: dict[str, int]; action: ResidueAction; reasons: list[str]
    backbone_unchanged: bool; template: TemplateResidue | None
    template_coords: dict[int, tuple[float, float, float]]           # matched atoms
    global_index: int                                                 # monomer index = PDB residue number - 1
    n_link / c_link: int | None; n_link_neighbours / c_link_neighbours: list[int]   # cut atoms (Q5, Q17)
    cb_atoms: list[int]                                               # heavy substituents of CA (graph)
    def fixed_coords(self) -> dict[int, xyz]   # KEEP: all matched; else backbone if backbone_unchanged; else {}
@dataclass
class CrosslinkInfo:
    atoms: tuple[int, int]; residues: tuple[int, int]
    status: str            # present | new | compatible | incompatible | unchecked
    template_distance: float | None; allowed_distance: float | None
    handling: str | None   # None (both ends kept) | internal | merged | anchored
    anchored_atoms: list[int]
@dataclass
class FragmentSpec:
    fragment_id: str; chains: list[int]; residue_indices: list[int]  # GLOBAL residue indices (after merge)
    target_residues: list[int]                                        # residues whose atoms will be grafted
    n_boundary: list[int]; c_boundary: list[int]                      # real boundary atoms (design idx)
    synthetic_caps: list[dict]                                        # {cap: ACE|NME, side, residue, reason}
    crosslinks: list[CrosslinkInfo]                                   # handled or flagged
    anchors: dict[int, tuple[float, float, float]]                    # design idx → template xyz
def classify_residues(rd_mol, pp_mol, mappings: dict[int, ChainMapping], options=None, *,
                      backbone_by_chain) -> list[ResidueUnit]
def find_circular_chains(rd_mol, units) -> set[int]
def find_crosslinks(rd_mol, units, circular_chains) -> list[CrosslinkInfo]
def apply_new_crosslinks(units, crosslinks) -> None
def build_windows(units: list[ResidueUnit], flank_size: int, *, circular_chains: set[int]) -> list[FragmentSpec]
def merge_windows(specs: list[FragmentSpec], units, *, circular_chains) -> list[FragmentSpec]
def assign_boundaries(spec, units, *, circular_chains, max_extension=2) -> bool     # True if extended
def attach_crosslinks(rd_mol, specs, units, crosslinks, *, circular_chains) -> list[FragmentSpec]
def select_anchors(spec: FragmentSpec, units, anchor_atom_set: str) -> dict[int, tuple[float, float, float]]
def build_rebuild_plan(rd_mol, pp_mol, mappings, template_options, *, backbone_by_chain) -> RebuildPlan

# fragments.py  (as delivered in PR 8)
@dataclass
class Fragment:
    spec: FragmentSpec; mol: Chem.Mol                  # heavy atoms (Kekulé-cut) + explicit Hs, sanitized
    frag_to_full: dict[int, int]; full_to_frag: dict[int, int]
    coord_map: dict[int, Point3D]                      # fragment idx → anchor point centred at the anchors' centroid
    anchor_points: dict[int, Point3D]; centroid: Point3D   # template frame
    window_atoms: set[int]; cap_atoms: set[int]; cut_atoms: list[int]; caps: list[dict]
def extract_fragment(rd_mol_heavy: Chem.Mol, spec: FragmentSpec, *, residue_atoms=None) -> Fragment
     # synthetic caps = the neighbour's link atoms (spec.synthetic_caps[*]["atoms"]) without anchors

# graft.py  (as delivered in PR 8)
@dataclass
class Candidate:
    conf_id: int; anchor_rmsd: float; clash_score: float; energy: float | None; score: float
    flags: list[str]; stereo_mismatches: list[dict]; worst_clashes: list[dict]
class GraftContext: mol (full heavy, one conformer), placed: set[int], topo, radii, stereo_reference
def place_candidates(frag: Fragment, conf_ids: list[int]) -> list[Candidate]   # Kabsch on anchor points
def score_in_context(ctx: GraftContext, frag, cand, graft_atoms, *, clash_factor) -> Candidate
     # score = (energy or 0) + 100·clash + anchor_rmsd (+1e6 on a stereo inversion); energy from PR 9
def graft(ctx: GraftContext, frag: Fragment, conf_id: int, atoms: Iterable[int]) -> None
def graft_atoms_for(frag, residue_atoms, scope: "targets" | "window") -> set[int]   # never anchors or caps

# modes/local_rebuild.py  (PR 8)
def run_local_rebuild(rd_mol_h, plan: RebuildPlan, resolved, *, force_trans_amides: bool,
                      embed_log=None, progress=None) -> LocalRebuildResult
     # raises RebuildPlanError (blocking plan, Q7) / FragmentRebuildError (reason, fragment_id; Q6)

# minimize.py  (as delivered in PR 9)
@dataclass
class MinimizationResult:
    force_field: str | None; converged: bool; n_iter: int; energy_before: float | None; energy_after: float | None
    restrained_atoms: int; fallback_reason: str | None; skipped: bool; stop: str | None; elapsed_s: float
def set_force_field(mol, force_field="MMFF94", *, conf_id=-1, mmff_props=None) -> (ff, name, fallback_reason)
     # MMFF94/MMFF94s (ε = 4r, 9 Å non-bonded list) -> UFF -> None; ignoreInterfragInteractions=False
def minimize_with_ff(ff, max_iterations, *, chunk=50, plateau=0.5) -> (converged, n_iter, stop)
     # stops on an energy plateau (< 0.5 kcal/mol per 50 iterations)
def minimize_with_position_restraints(mol, restrained: dict[int, Point3D], opts: MinimizationOptions) -> MinimizationResult
def minimize_movable(mol, movable, *, steps, force_field, mmff_props=None) -> (energy, force_field)   # context energy
# (hydrogens: modes/local_rebuild.add_hydrogens_like, PR 8)

# validate.py  (as delivered in PR 9)
@dataclass
class CheckResult:
    name: str; passed: bool; severity: Literal["info", "warning", "error"]; details: dict
    atoms: list[int]       # atoms behind the error-level findings (fragment attribution; not serialised)
def check_stereo(reference: Chem.Mol, mol3d: Chem.Mol) -> CheckResult          # centres + E/Z double bonds
def check_omegas(mol3d, peptide_bonds, template_omegas, tol_deg) -> CheckResult
def check_clashes(mol3d, *, factor: float, severe_factor: float) -> CheckResult
def check_template_rmsd(mol3d, kept_atoms: dict[int, Point3D], *, tolerance) -> CheckResult
# graft.py (PR 9): ContextEnergy(ctx, frag, graft_atoms, conf_ids, *, force_field, steps, cutoff=6 Å);
#   score_in_context(..., energy=ContextEnergy) -> score = energy + 100·clash + anchor_rmsd
# modes/local_rebuild.py (PR 9): peptide_bonds(heavy, units, fixed), validate_structure(...)

# bounds.py
def template_bounds_matrix(mol, anchors: dict[int, Point3D], tolerance: float
                          ) -> tuple[np.ndarray, list[BoundsConflict]]
def preflight_conflicts(mol, anchors, *, slack: float = 0.05) -> list[BoundsConflict]
def template_has_cis_peptide(slot_backbones, threshold_deg: float = 30.0) -> bool
```

---

## 3. E — Shared embedding options

### 3.1 Library choice

The project uses stdlib `dataclasses` (`app/lib/conformer.py`, `app/lib/ccd_handlers.py`); `pydantic` is
not a dependency.

- **Decision (Q2): stdlib dataclasses with field metadata** (`min`, `max`, `enum`, `advanced`, `help`,
  `modes`). A helper of about 150 lines provides `validate()`, `to_json_schema()` and `from_dict()`.
- `pydantic>=2` was considered (validation and JSON Schema out of the box) and rejected, to avoid a new
  dependency.

### 3.2 Data model

```python
SCHEMA_VERSION = 1

@dataclass
class EmbeddingOptions:                       # RDKit
    method: Literal["ETKDGv3", "srETKDGv3", "ETKDGv2", "KDG"] = "ETKDGv3"
    random_seed: int = -1                     # -1: random base seed (logged); >=0: deterministic seed_k = base + k
    max_iterations: int | None = None         # None → mode default; 0 = RDKit default (10 × n_atoms)
    timeout_s: float | None = None            # per Embed* call; ignored (logged) if RDKit lacks `timeout`
    use_random_coords: bool | None = None
    force_trans_amides: Literal["auto", "true", "false"] | None = None
    enforce_chirality: bool | None = None
    use_exp_torsion_angle_prefs: bool | None = None
    use_basic_knowledge: bool | None = None
    use_small_ring_torsions: bool | None = None
    use_macrocycle_torsions: bool | None = None
    ignore_smoothing_failures: bool | None = None
    num_threads: int | None = None            # 0 = all cores (RDKit semantics)
    prune_rms_thresh: float | None = None
    box_size_mult: float | None = None
    attempt_schedule: list[tuple[float, int]] | None = None   # (anchor ratio, attempts) — legacy "mapping_ratios"
    time_budget_s: float | None = None        # whole embedding stage; stop scheduling new attempts afterwards

@dataclass
class TemplateOptions:
    template_mode: Literal["local_rebuild", "global_restrained"] = "local_rebuild"
    flank_size: int = 2                       # 0..6
    anchor_atom_set: Literal["backbone", "backbone_cb", "flank_heavy"] = "backbone"
    restraint_mode: Literal["coordmap", "bounds_tolerance"] = "coordmap"      # mode B
    template_bounds: bool = True              # widen bounds to contain template distances (§5), modes A and B
    bounds_tolerance: float = 0.3             # Å, 0.05..2.0
    fallback_to_local_rebuild: bool = True    # B → A on failure
    on_fragment_failure: Literal["fail", "fallback_global", "warn"] = "fail"   # mode A, after retries (Q6)
    n_fragment_conformers: int = 10           # 1..100
    fragment_attempts: int = 3                # Embed* calls per fragment (new seeds) before giving up
    graft_scope: Literal["targets", "window"] = "targets"
    max_rebuild_fraction: float = 0.6         # above → route to global_restrained (logged) (Q4)
    clash_factor: float = 0.7                 # × (r_vdW,i + r_vdW,j)
    severe_clash_factor: float = 0.5
    omega_tolerance_deg: float = 30.0

@dataclass
class MinimizationOptions:
    enabled: bool = True
    force_field: Literal["MMFF94", "MMFF94s", "UFF"] = "MMFF94"   # MMFF* → UFF fallback if params missing
    restraint_tolerance: float = 0.3          # Å, flat-bottom (maxDispl)
    restraint_force_constant: float = 1000.0  # kcal/mol/Å² (Q22; was 100)
    max_iterations: int = 2000
    context_minimize_steps: int = 200         # short local relaxation used for candidate scoring

@dataclass
class LoggingOptions:
    track_failures: bool = True
    debug_per_attempt: bool = False
    debug_max_calls: int = 20

@dataclass
class ConformerOptions:
    schema_version: int = SCHEMA_VERSION
    preset: Literal["fast", "default", "thorough", "custom"] = "default"
    embedding: EmbeddingOptions = field(default_factory=EmbeddingOptions)
    template: TemplateOptions = field(default_factory=TemplateOptions)
    minimization: MinimizationOptions = field(default_factory=MinimizationOptions)
    logging: LoggingOptions = field(default_factory=LoggingOptions)

@dataclass(frozen=True)
class ResolvedOptions:          # every None replaced by the mode default; what is stored with the job
    mode: Literal["no_template", "global_restrained", "local_rebuild"]
    options: ConformerOptions
    rdkit: dict                 # capabilities snapshot (version, has_timeout, ...)
    fingerprint: str
    sources: dict[str, str]     # field path → "default" | "preset" | "legacy_embed_params" | "user"
```

**Per-mode defaults** for fields left as `None`. The no-template column lists the values in effect today:

| Field | no_template (legacy) | global_restrained (B) | local_rebuild fragments (A) |
|---|---|---|---|
| method | ETKDGv3 | ETKDGv3 | ETKDGv3 |
| max_iterations | 0 | 200 | 0 (small fragments) |
| timeout_s | 50 until PR 6, then auto: clamp(0.2 s × n_atoms, 30, 300) (Q16) | auto: clamp(0.2 s × n_atoms, 30, 300) | 10 |
| use_random_coords | true | true | true |
| force_trans_amides | `true` (RDKit default) | `auto` | `auto` |
| enforce_chirality | false | false + post-embedding stereo check (finding §1.3 #21) | true |
| use_exp_torsion_angle_prefs | true | true | true |
| use_basic_knowledge | true (in effect today) | true | true |
| use_small_ring_torsions | false | false | false |
| use_macrocycle_torsions | true | true | true |
| ignore_smoothing_failures | false (in effect today) | false | false |
| num_threads | 1 (in effect today) | 1 | half the CPU cores (Q8) |
| prune_rms_thresh | -1 | -1 | 0.5 |
| box_size_mult | 2.0 | 2.0 | 2.0 |
| attempt_schedule | `[(1.0,10),(0.9,10),(0.8,20),(0.5,50)]` | `[(1.0,3),(0.8,3),(0.5,4)]` | n/a (`fragment_attempts`) |
| time_budget_s | none (Celery limit) | 1500 | 1500 (whole job) |

**Presets** only change fields of modes A and B. The no-template path always uses the legacy column,
unless the user overrides a field explicitly.

| Preset | flank_size | n_fragment_conformers | fragment_attempts | B max_iterations / timeout | minimization.max_iterations |
|---|---|---|---|---|---|
| fast | 1 | 4 | 2 | 50 / auto × 0.5 | 500 |
| default | 2 | 10 | 3 | 200 / auto | 2000 |
| thorough | 3 | 30 | 5 | 1000 / auto × 2 | 5000 |

**Resolution order:** RDKit and mode defaults → preset → legacy `embed_params` adapter → explicit
`embedding_options` fields. The `sources` field records where each value came from.

**Legacy adapter** (`options_from_legacy_embed_params`):

| Legacy key | Mapping |
|---|---|
| `use_random_coords` | `use_random_coords` |
| `timeout` | `timeout_s` |
| `enforce_chirality` | `enforce_chirality` |
| `track_failures` | `logging.track_failures`, but tracking is always forced on |
| `method` | String → enum. A callable is accepted only in-process; JSON payloads never carry one. |
| `ignore_smoothing_failures`, `num_threads`, `use_basic_knowledge` | **Applied when sent explicitly by the client** (decision Q3); recorded with source `legacy_embed_params`. When absent, the mode default applies, i.e. today's values. The internal defaults dict of `update_parameters` (`True`, `4`, `False`) is no longer used as a source, because those values were never applied. |
| `custom_bounds` | Rejected (it was never JSON-serialisable). |

The frontend never sends these three keys, so no production job changes behaviour.

**Validation** covers ranges and enums, plus these cross-field rules:

- `severe_clash_factor` must be lower than `clash_factor`;
- every `attempt_schedule` ratio is in (0, 1] and every count is positive;
- `time_budget_s` must be lower than `CELERY_TASK_SOFT_TIME_LIMIT - 60`.

A validation error on job creation returns HTTP 400 with
`{status:"error", message, data:{errors:[{path, message}]}}`.

### 3.3 Parameter factory

`build_embed_params` is the only place that creates `EmbedParameters`. It:

1. creates a fresh `getattr(rdDistGeom, method)()` on every call;
2. sets every field explicitly, without relying on RDKit defaults. Every option of §3.2 therefore reaches
   RDKit, which fixes finding §1.3 #1;
3. sets `timeout` only if `capabilities.has_timeout`; otherwise it records `timeout_unsupported` once per job;
4. always sets `trackFailures = True`;
5. applies `SetCoordMap` and `SetBoundsMat`.

Callers to migrate:

- `set_parameters`, which becomes a thin wrapper around the factory;
- the hard-coded `ETKDGv3()` in `preset_backbone_dihedrals`;
- the `ETKDGv2()` in `assign_chirality_geometric` (deprecated but still re-exported by `pypept_service`, Q11);
- all fragment embeddings.

A grep-based test checks that no `ETKDG` or `EmbedParameters(` construction remains outside `params.py`.

### 3.4 JSON Schema (generated, abridged)

```json
{
  "$schema": "https://json-schema.org/draft/2020-12/schema",
  "$id": "pepedit/conformer-options/v1",
  "type": "object",
  "properties": {
    "schema_version": {"const": 1},
    "preset": {"enum": ["fast", "default", "thorough", "custom"], "default": "default"},
    "embedding": {
      "type": "object",
      "properties": {
        "method": {"enum": ["ETKDGv3", "srETKDGv3", "ETKDGv2", "KDG"], "default": "ETKDGv3",
                   "x-advanced": false, "description": "Distance-geometry variant."},
        "random_seed": {"type": "integer", "minimum": -1, "maximum": 2147483647, "default": -1, "x-advanced": true},
        "max_iterations": {"type": ["integer", "null"], "minimum": 0, "maximum": 100000, "x-advanced": true},
        "timeout_s": {"type": ["number", "null"], "minimum": 0, "maximum": 600},
        "force_trans_amides": {"enum": ["auto", "true", "false", null], "x-advanced": true},
        "...": "one entry per field of §3.2"
      },
      "additionalProperties": false
    },
    "template": {"...": "TemplateOptions"},
    "minimization": {"...": "MinimizationOptions"},
    "logging": {"...": "LoggingOptions"}
  },
  "additionalProperties": false
}
```

Custom keywords used by the frontend:

- `x-advanced`: render the field in the collapsed "Advanced" section;
- `x-modes`: the modes that use the field;
- `x-unit`: unit shown next to the field;
- `x-requires-rdkit`: minimum RDKit version (for example `timeout_s` → `2025.03`).

---

## 4. A — Local rebuild of edited residues (new default with template)

### 4.1 Pipeline

```text
local_rebuild(rd_mol_H, pp_mol, mapping, template_pdb, opts, log)
 0. heavy = RemoveHs(rd_mol_H) keeping props/residue info; full_idx property on each heavy atom
 1. template_residues = extract_slot_residues(...)                 # all heavy atoms, altloc resolved
    units = classify_residues(...)                                   # §4.2
    if rebuild fraction > max_rebuild_fraction or unmapped chain → route to B (logged)
 2. conf = new Conformer(heavy); copy template xyz for every KEEP atom (+ backbone of REBUILD_SIDECHAIN)
 3. specs = merge_windows(build_windows(units, flank_size))          # §4.3
 4. for spec in specs (ordered N→C; fragments are independent once boundary atoms are fixed):
      frag = extract_fragment(heavy, spec)                           # §4.4
      for attempt in range(fragment_attempts):
          params = build_embed_params(opts.fragment, seed=..., coord_map=frag.coord_map,
                                      force_trans_amides=auto_from_template(spec))
          ids = run_embed_call(frag.mol, params, num_confs=n_fragment_conformers, ctx=..., log=log)
          if ids: break
      cands = [score_in_context(heavy, frag, c) for c in place_candidates(frag, ids)]   # §4.6
      best = min(cands, key=score); graft(heavy, frag, best.conf_id, atoms=targets or window)
      log.fragment_result(spec, candidates summary, chosen)
 5. molH = add_hydrogens_with_coords(heavy); Conformer.fix_hydrogen_atom_names(molH)
 6. minimize_with_position_restraints(molH, restrained = template heavy atoms (KEEP + anchors))
 7. checks = validate(...)  → log; on error: next-best candidate (once) → on_fragment_failure (§4.8)
 8. align_conformers_to_points(molH, ref_points)  # no-op in practice (template frame already)
```

### 4.2 Residue classification (`classify_residues`)

Each designed residue is one BILN monomer. Its atoms are located by the residue number and chain stored
in `AtomPDBResidueInfo`, cross-checked against `pp_mol.monomers[*]['offset']`. Each residue then gets one
action:

| Condition | Action | Edited-residue backbone mapped? |
|---|---|---|
| Mapped, observed slot; same residue identity; all heavy atoms matched; same chirality | `keep` | – |
| Same as `keep`, but some side-chain heavy atoms are missing in the template (backbone-only template, missing atoms) | `rebuild_sidechain` | yes |
| Different residue identity, **same backbone class** | `rebuild_full` → *`rebuild_sidechain` since Q17* | yes |
| Different backbone class: N-methylation (extra heavy neighbour on N), Pro ↔ non-Pro, D/L change, β/γ amino acid (no α N-CA-C(=O) match or a longer N…C path), non-amino-acid monomer | `rebuild_full` | **no** |
| Slot unresolved / unconstrained / masked / partial (< 4 backbone atoms) | `rebuild_full` | only the validated atoms |
| No slot (outside `start..end`, beyond design, chain without mapping) | `unmapped` (window extends to chain end) | no |

**Residue identity** is the designed PDB residue code (`AtomPDBResidueInfo.GetResidueName()`) compared
with the template `resname`. Modified-residue aliases (MSE→MET, etc.) are normalised first, using the
existing `MODRES`/`is_modified` data.

*As delivered (PR 7b, decision Q17):* residue and atom names do not decide anything.

- `template_model.match_residue` matches the designed residue's heavy-atom graph onto the template
  residue's graph (bonds inferred from distances). The result is one of:
  - `full`: same atoms and bonds;
  - `template_subset`: the template lacks designed atoms (incomplete template, or a larger designed
    side chain);
  - `design_subset`: the template has extra atoms;
  - `failed`.

  Among symmetric matches, the one agreeing with the most atom names, then without geometry issues, is
  kept.
- Geometry checks on matched atoms whose heavy neighbours are all matched:
  - every designed stereocentre (graph R/S) must keep its handedness from the template coordinates;
  - C/N centres with 3 heavy neighbours must be planar when sp2/aromatic (height < 0.25 Å) and
    pyramidal when sp3 carbon (height > 0.20 Å). For example, a Cha design on a Phe template fails.
- The template's D/L is computed from the CA substituent found in the bond graph, not from an atom
  named CB.
- Actions:

  | Situation | Action | Reasons |
  |---|---|---|
  | Same backbone class, `full` match, no geometry issue | `keep` | – |
  | Same backbone class, `full` match with issues | `rebuild_sidechain` | `stereo_changed` / `geometry_changed` |
  | Same backbone class, `template_subset` | `rebuild_sidechain` | `missing_atoms` |
  | Same backbone class, `design_subset` | `rebuild_sidechain` | `extra_template_atoms` |
  | Same backbone class, `failed` | `rebuild_sidechain` | `sidechain_changed` |
  | Designed monomer without an alpha backbone (`not_amino_acid` slot): `full` match without issues | `keep` | – |
  | Designed monomer without an alpha backbone: anything else | `rebuild_full` | `not_amino_acid` |

  `identity_changed` and `atom_match_failed` no longer exist. `rebuild_sidechain` means "backbone
  N/CA/C/O anchored from the template, everything else rebuilt"; `details` carries `atom_match`,
  `template_resname`, `atoms_without_template` and `geometry_issues`.
- `template_model.RESNAME_ALIASES` (MSE→MET, HID/HIE/HIP/HSD/HSE/HSP, CYX/CYM, ASH, GLH, LYN) remains
  only for backbone-only template residues: their N class comes from the residue name (Pro-like → ring,
  standard → H).
- A missing terminal OXT gives `rebuild_sidechain` (`missing_atoms`).
- **Limitation:** the template slot model (`structures._chains_from_pdb`) lists only residues with an
  alpha carbon (or a CCD amino-acid code). A non-amino-acid template residue with generic atom names
  (e.g. statine `ST0`, atoms `C1`…`O11`) is therefore not a slot, and the designed monomer placed there
  is always rebuilt. Changing this touches the shared slot model, the mapping UI and mode B; it is not
  done here.

Users can still force a rebuild with the existing manual masks, since masked slots are rebuilt (Q1).

### 4.3 Windows and merging

- **Window.** For each target residue *i* on chain *c*, the window is `[i-k, i+k]`, clipped to the chain.
  For head-to-tail cyclic chains, indices wrap around.
- **Merging.** Two windows are merged when their residue intervals overlap **or are separated by at most
  one residue**. With a one-residue gap, the boundary atoms of both windows (C/O/CA on one side, N/CA on
  the other) would come from the same residue and conflict. Merging is transitive.
- **Flanking residues that also need a rebuild.** If a flanking residue is itself `rebuild_*` or
  `unmapped`, it becomes a target of the same window. The window is then extended so that *k* real
  anchored residues remain on that side when available.
- Window atoms without template coordinates are never anchors.

### 4.4 Fragment extraction and capping

**Atom set.** The fragment contains all heavy atoms of the window residues, plus boundary atoms:

- **N-side cut** (residue *i-k-1*): `C`, `O` and `CA`.
- **C-side cut** (residue *i+k+1*): `N` plus **all heavy neighbours of that N inside the residue**. This
  means `CA`, plus `CD` for Pro and the N-methyl carbon for N-methylated residues. Keeping them preserves
  the amide's substitution pattern and therefore its cis/trans energetics. This is a deliberate refinement
  of the spec (see Q5).

*As delivered (PR 7b, Q17):* a cut is made at the **link atom**, the atom of the neighbouring residue
bonded to the window. The link atom and its heavy neighbours in that residue are kept. For amino acids
this gives exactly the C/O/CA and N/CA (+ CD / N-methyl C) sets above. Non-amino-acid monomers are cut
the same way. Link atoms are chosen per consecutive pair:
1. the C–N bond when both residues are amino acids;
2. otherwise a bond involving the previous residue's C or the next residue's N;
3. otherwise the first bond between the two residues.

A head-to-tail chain also links its last residue to its first. Any other inter-residue bond is a
crosslink.

**Construction.**

- The fragment is built by deleting atoms from a `Chem.RWMol`, in descending index order. An atom
  property keeps the `frag_to_full` mapping.
- On cut atoms: `SetNoImplicit(False)` and `SetNumExplicitHs(0)`, then `SanitizeMol` and
  `AddHs(addCoords=False)`.
- Valences are completed with hydrogens, so the boundary CA becomes a methyl. The fragment ends are
  therefore real Ace/NMe-like caps.
- Protonation states come from the full protonated molecule; formal charges are copied to the fragment.

**Anchoring and cap fallback.**

- Boundary atoms are **always anchors**; by construction they have template coordinates.
- If the boundary residue has no mappable atom (unresolved, non-amino-acid, chain break), the window is
  first extended outward, up to `flank_size + 2`.
- If that still fails, a synthetic Ace (N-side) or NMe (C-side) cap is attached without anchors. A
  `cap_fallback` entry is logged with the residue, side and reason.

**Chain termini.** Windows that reach the first or last residue keep the real terminal groups (free amine,
carboxylate, `ac`/`am` caps), with their template coordinates when present.

**Crosslinks.** A crosslink is any bond between a window atom and a non-window atom, other than the two
backbone cut bonds.

| Case | Handling |
|---|---|
| Partner residue is `keep` (disulfide, lactam, staple to an unchanged residue) | Add the partner's heavy atoms on the shortest path from the crossing atom to the partner CA as extra anchored boundary atoms (e.g. SG, CB, CA for Cys). Logged `crosslink_anchored`. |
| Partner residue is also rebuilt | Merge both windows into **one fragment**. It may be non-contiguous in sequence, but it is connected through the crosslink. Logged `crosslink_merged`. |
| Head-to-tail cyclization | Circular window indexing (see §4.3). If the whole ring has fewer than 2k+3 residues, the fragment is the whole chain. |
| Crosslink absent from the template (new link), with both ends further apart in the template than 2 × bond length + 2 Å | **Fail the job** (decision Q7) with `crosslink_incompatible_with_template`, naming both residues and their template distance. The failure is also shown beforehand in the `template_mapping_report` pre-flight. The user can switch to `template_mode="global_restrained"` explicitly. |
| Inter-chain crosslink | Same rules; windows may span chains. |
| *(PR 7)* New link between two atoms that both keep template coordinates, within reach | Status `new`: both ends are rebuilt (`rebuild_sidechain`, or `rebuild_full` when the crossing atom is a backbone atom; reason `new_crosslink`), so their windows are merged. |

*As delivered (PR 7):* each crosslink is checked from the atoms nearest to each crossing atom that keep
template coordinates. The allowed distance is `2 × (summed ideal bond lengths between them) + 2 Å`;
for two fixed crossing atoms this is the `2 × bond length + 2 Å` above. Statuses: `present` (both
crossing atoms fixed, within bond length + 0.5 Å), `new`, `compatible`, `incompatible`, `unchecked`
(an end has no fixed atom in its residue). `incompatible` makes `rebuild_plan.blocking` true only
when the plan routes to `local_rebuild`.

### 4.5 Anchor sets

| `anchor_atom_set` | Anchored atoms |
|---|---|
| `backbone` (default) | N, CA, C, O of the non-target window residues, plus the boundary atoms |
| `backbone_cb` | As `backbone`, plus CB of those residues when present in both design and template |
| `flank_heavy` | All matched heavy atoms of the non-target window residues, plus the boundary atoms |

The backbone N, CA, C, O of a target residue is added **only if `backbone_unchanged`** (§4.2).

### 4.6 Placement, grafting and scoring

**Embedding frame.** The fragment coordMap is centred at the anchors' centroid, and the fragment uses
template-consistent bounds (§5 *Frame and bounds*). The conformers are then placed back in the template
frame as below.

**Placement.**

- Each conformer is aligned with
  `AllChem.AlignMol(frag.mol, ref_mol, prbCid=cid, atomMap=[(frag_idx, ref_idx)…])`.
- The reference is a lightweight mol built from the anchor points. `align_conformers_to_points` already
  implements the same transform from bare points and can be reused instead.
- A candidate is flagged if its anchor RMSD is above 0.5 Å.

**Grafting.**

- Graft scope `targets` (default): copy the coordinates of target-residue atoms only. Flanking side chains
  keep their template coordinates and relax during the final minimisation.
- Graft scope `window`: graft every non-anchor atom of the window.

**Scoring in the full-molecule context.**

- `clash_score` = Σ `max(0, f·(r_i + r_j) − d)²`. The sum runs over heavy-atom pairs (grafted atom ×
  rest of the molecule) more than three bonds apart. `f` is `clash_factor`.
- `energy` = MMFF energy of the full heavy+H context (UFF as fallback), after `context_minimize_steps`
  steps with every non-grafted atom fixed (`ff.AddFixedPoint`).
- `score = energy + w·clash_score`, with w = 100. The minimised coordinates of the chosen candidate are
  kept.

### 4.7 Hydrogens and final minimisation

**Hydrogens.**

- `Chem.AddHs(heavy, addCoords=True, addResidueInfo=True)`.
- `RemoveHs` keeps the hydrogen counts on heavy atoms, so this restores the same hydrogens as the
  protonated input.
- `Conformer.fix_hydrogen_atom_names` then renames them, as in the current pipeline.

**Minimisation.**

- **Restrained atoms:** every template heavy atom, i.e. KEEP atoms, plus the backbone of
  `rebuild_sidechain` targets and of targets whose backbone is unchanged.
- **MMFF94 / MMFF94s (preferred):** `MMFFHasAllMoleculeParams` → `MMFFGetMoleculeForceField` →
  `MMFFAddPositionConstraint(idx, maxDispl=tol, forceConstant=k)` on each restrained atom.
- **UFF fallback**, used when MMFF parameters are missing: `UFFHasAllMoleculeParams` →
  `UFFAddPositionConstraint`.
- **Neither available:** minimisation is skipped and logged as a `minimization_skipped` warning.
- The prototype helpers in `app/lib/conformer_test.py` (`set_force_field`, `minimize_with_ff`) are a
  starting point. They will be moved into `minimize.py` and covered by tests, not imported from the
  prototype file.

### 4.8 Validation (each check recorded, §7.3)

| Check | Method | Severity on failure |
|---|---|---|
| Stereo | Input stereo from the molecular graph (`FindMolChiralCenters(useLegacyImplementation=False, includeUnassigned=True)` + double-bond stereo) vs `AssignStereochemistryFrom3D` on a copy; per-atom mismatches with residue labels | error |
| Omega | For each peptide bond: when both residues have template backbone, |ω − ω_template| ≤ `omega_tolerance_deg` and the cis/trans class is preserved. For bonds touching rebuilt residues without template, trans is expected (cis tolerated on X-Pro, as a warning). | error / warning |
| Clashes | Heavy-atom pairs > 3 bonds apart with d < `severe_clash_factor·(r_i+r_j)` → error; < `clash_factor·(…)` → warning (count + worst 10 pairs) | error / warning |
| Template fidelity | RMSD and max displacement of restrained heavy atoms after minimisation | warning if max > 2 × tolerance |

On a validation error, the fragment is retried once with the next-best candidate. If embedding or
validation still fails, `template.on_fragment_failure` decides (decision Q6):

| Value | Behaviour |
|---|---|
| `fail` (default) | The job fails with `error.type="FragmentRebuildError"`. The message names the fragment and the failing check. The full log is kept and downloadable. |
| `fallback_global` | Run mode B once on the whole molecule. This is logged as a fallback, and B never falls back to A again in the same job. |
| `warn` | Return the best structure. Failed checks are kept in `result_ref.validation` and the job carries `warnings`. |

Validation results are always attached to the job's `result_ref`.

---

## 5. B — Improved global restrained embedding

Mode B is kept as `template_mode="global_restrained"`. It is also used automatically when mode A is not
applicable.

### Anchors

Backbone heavy atoms only: the current `build_slot_mapping` output, unchanged. Hydrogens are never
restrained.

### Frame and bounds (applied to every template embedding)

- **Centring.** The coordMap is translated to the centroid of its anchors before embedding (finding
  §1.3 #15). The result is then superposed back onto the template frame with
  `align_conformers_to_points`. This also applies to each fragment in mode A.
- **Template-consistent bounds** (`template.template_bounds: true`). Starting from
  `GetMoleculeBoundsMatrix`, each anchor-pair interval is widened to contain the template distance ±
  0.05 Å. For N···O anchor pairs closer than 3.5 Å (backbone H-bonds), the lower bound of the H(N)···O
  pair is set to 1.6 Å. The matrix is then smoothed and passed with `SetBoundsMat`, together with the
  coordMap. Widening never makes the bounds infeasible, so the smoothing cannot fail because of it
  (finding §1.3 #17).

### `restraint_mode="coordmap"`

The current mechanism: exact `SetCoordMap` (now centred, with template-consistent bounds), driven by the
`attempt_schedule` (random subsampling of anchors). It now also uses a finite `max_iterations`,
`timeout_s` and `time_budget_s`.

### `restraint_mode="bounds_tolerance"`

1. Compute the default bounds: `bm = rdDistGeom.GetMoleculeBoundsMatrix(mol)`.
2. For **every pair** of anchors, set `lb = max(lb_topo, d − tol)` and `ub = min(ub_topo, d + tol)`.
   - If `d ± tol` lies outside the topological interval, the pair is a *conflict*: keep the topological
     bounds and record the pair.
3. Run `DistanceGeometry.DoTriangleSmoothing(bm)`.
   - On failure, record `BOUNDS_INCONSISTENT`, then drop the most conflicting pairs and retry (at most
     three rounds).
4. Pass the result with `params.SetBoundsMat(bm)` and embed without a coordMap.
5. Superpose the result on the template (`align_conformers_to_points`).

This replaces the unused `update_bounds_matrix_from_templates`, which only restrained atoms that were
neighbours in sorted index order.

### `force_trans_amides="auto"`

- ω is computed from CA(i), C(i), N(i+1), CA(i+1) in `slot_backbones`, for each pair of mapped
  consecutive residues.
- If any pair has |ω_template| < 30°, `forceTransAmides` is False; otherwise it is True.
- The resolved value and the residues that triggered it are logged.

### Pre-flight conflict check

`preflight_conflicts` runs before embedding and is also exposed in `template_mapping_report`. Each
conflict has a `kind`: `bond_length`, `hbond` or `geometry` (finding §1.3 #20). The report gives counts
per kind and the largest `geometry` violation. Clients can skip the check with `"preflight": false`;
it adds ~1.4 s to the 8FLQ report. It reports:

- anchor pairs whose template distance violates the default bounds by more than 0.05 Å;
- cis bonds when `force_trans_amides` resolves to true;
- chirality mismatches (already reported today).

This tells the user, *before* the run, why mode B is likely to fail.

### Fail fast

- Defaults: `max_iterations=200`, `time_budget_s=1500` (below the Celery soft limit of 1800 s).
- **`timeout_s` scales with size** (finding §1.3 #16): `null` resolves to
  `clamp(0.2 s × n_atoms, 30, 300)` s. For 8FLQ (580 atoms) that is 116 s; a 10-mer gets 30 s. The
  resolved value is stored with the job. Presets multiply it by 0.5 (fast), 1 (default) or 2 (thorough).
- The schedule stops when the budget is used up, and the log records `EXCEEDED_BUDGET`.

### Implementation notes (PR 6)

- **Cis templates.** Template-consistent bounds are skipped when the template has a cis peptide bond:
  `GetMoleculeBoundsMatrix` has no `forceTransAmides` argument and always forces trans amides. The
  log records `template_bounds_skipped`.
- **Tolerance mode.** Bounds are tightened to `tolerance`, then `2×` and `4×` if smoothing fails, then
  widened only. A fallback to `coordmap` is logged.
- **No anchors.** Mode B uses its own schedule, not the 60-attempt default of the former code.
- **Fallback to mode A.** Until mode A exists (PR 8), a failed mode-B job logs `fallback_unavailable`.

### Fallback

On failure, if `fallback_to_local_rebuild=True`, mode A runs once. If A then fails, the job fails: a
fallback never chains back, whatever `on_fragment_failure` says.

*As delivered (PR 9, Q21):* the flag must be sent explicitly by the client; a plan of the fallback A that
routes to B, or an A fragment failure with `fallback_global`, logs `fallback_not_chained`.

---

## 6. C — No-template path

`generate_conformer`, with or without SS constraints, keeps exactly:

- the `iterative_embed` semantics: the 90-attempt schedule, random seeds, coordMap subsampling for SS
  constraints, and the inverted `embedFragmentsSeparately` setting (§1.3 #8);
- `preset_backbone_dihedrals`;
- `translate_fragments`.

The only changes are:

1. **Parameters.** `EmbedParameters` are built by `build_embed_params` using the legacy column of §3.2,
   which reproduces today's values, including the keys that are currently ignored.
2. **Seeds.** Seeds are drawn from `random.Random(base_seed)`. With `random_seed=-1` the base seed is
   itself random, as today, but it is logged so a run can be replayed.
3. **Logging.** Every call goes through `run_embed_call`, which records failure counts, timing and a log
   entry. Progress events keep their current keys, with the new ones added.

**Equivalence tests.**

- With a fixed seed, the legacy code path and the new path produce identical coordinates (RMSD = 0) on
  three small peptides, one of them with SS constraints.
- `trackFailures=True` does not change sampling: the same seed gives the same coordinates with tracking
  on or off.

---

## 7. D — Failure tracking and user-facing logs

### 7.1 Call wrapper

`run_embed_call`:

1. builds the context record;
2. starts the existing ticker thread, which sends progress every second with the extra fields `mode`,
   `fragment_id`, `iteration` and `failure_counts_last`;
3. calls `EmbedMolecule` or `EmbedMultipleConfs`;
4. reads `params.GetFailureCounts()` (reset per call, §1.6) and maps indices to names with
   `rdDistGeom.EmbedFailureCauses.values` (names cached in `capabilities`);
5. appends an `EmbedCallRecord` and sends a `finished` progress event.

If RDKit has no `timeout`, a running C++ call cannot be interrupted. In that case the budget is only
checked between calls, and the record carries `timeout_enforced=false`.

### 7.2 Data model

```json
{
  "schema_version": 1,
  "job_id": "…",
  "mode": "local_rebuild",
  "rdkit": {"version": "2026.03.2", "has_timeout": true, "failure_causes": ["INITIAL_COORDS", "…"]},
  "options_fingerprint": "a1b2c3d4e5f6",
  "started_at": "…", "finished_at": "…", "outcome": "success",
  "summary": {
    "embed_calls": 7, "conformers_obtained": 30, "elapsed_s": 12.4,
    "failure_totals": {"INITIAL_COORDS": 12, "CHECK_CHIRAL_CENTERS": 3},
    "fallbacks": [{"from": "global_restrained", "to": "local_rebuild", "reason": "budget_exhausted"}],
    "hints": [{"code": "restraints_inconsistent", "message": "…", "evidence": {"INITIAL_COORDS": 0.8}}]
  },
  "entries": [
    {
      "type": "embed_call",
      "seq": 3,
      "ts": "…",
      "mode": "local_rebuild",
      "iteration": 1,
      "fragment_id": "A:7-11",
      "residue_range": ["A:LEU7", "A:ALA11"],
      "num_atoms": 112, "anchors_used": 14, "anchors_total": 14, "mapping_ratio": null,
      "conformers_requested": 10, "conformers_obtained": 10,
      "seed": 123456, "elapsed_s": 0.84, "timeout_s": 10, "timeout_enforced": true,
      "outcome": "success",
      "return_code": 0,
      "failure_counts": {"INITIAL_COORDS": 2, "FINAL_CHIRAL_BOUNDS": 1},
      "synthetic_cause": null,
      "params_hash": "9f8e7d6c5b4a"
    },
    {"type": "fragment_result", "fragment_id": "A:7-11", "candidates": 10, "chosen_conf": 4,
     "scores": {"best": -153.2, "median": -120.1}, "anchor_rmsd": 0.12, "clash_score": 0.0},
    {"type": "cap_fallback", "fragment_id": "A:1-4", "side": "N", "residue": "A:ac0", "reason": "no_mappable_atom"},
    {"type": "crosslink", "fragment_id": "A:7-11", "kind": "disulfide", "handling": "anchored", "partner": "A:CYS22"},
    {"type": "validation", "scope": "fragment|final", "fragment_id": "A:7-11",
     "checks": [{"name": "stereo", "passed": true, "severity": "error", "details": {}}]},
    {"type": "minimization", "force_field": "MMFF94", "converged": true, "n_iter": 812,
     "energy_before": 512.3, "energy_after": 88.1, "restrained_atoms": 140, "fallback_reason": null},
    {"type": "notice", "code": "timeout_unsupported", "details": {"rdkit": "2024.03.5"}},
    {"type": "preflight", "conflicts": [{"i": "A:CA3", "j": "A:CA9", "d": 4.1, "lb": 4.4, "ub": 22.0}]}
  ]
}
```

**Field notes.**

- `outcome` (per call) is one of:
  - `success`;
  - `partial`: fewer conformers than requested;
  - `failed`;
  - `budget_exhausted`.
- `synthetic_cause` is one of:
  - `BOUNDS_INCONSISTENT`: the call returned −1 with all counts at zero (smoothing rejection, §1.6);
  - `WALL_TIMEOUT`: elapsed time reached the timeout on an RDKit version without `EXCEEDED_TIMEOUT`;
  - `NONE`.
- `params_hash` is the sha256 of the canonical JSON of the resolved embedding options plus the values
  resolved per call (`force_trans_amides`, coordMap size, bounds hash). The seed is excluded, so runs with
  identical settings share a hash.

**Storage.**

- **New collection `conformer_job_logs`**, keyed by `_id = job_id`, with the same `expires_at` TTL as the
  job.
  - Entries are appended with `$push` during the run, so polling sees them live.
  - The log is capped at 5000 entries. Beyond that, only aggregated counters are kept and `truncated=true`
    is set.
- **Job document:** gets a small `embed_log_summary` (the `summary` block above), returned by
  `serialize_job`.
- **`result_ref`:** gains `validation` (final checks) and keeps `template_warnings`.
- **`embedding_options`** (job document): the options actually used by the worker (mode, values, value sources, fingerprint), for reproducibility. Job creation only validates; the worker resolves again, so CPU-dependent values (e.g. `num_threads` in local rebuild) reflect the worker host.

### 7.3 Cause glossary (served to the frontend, §8)

| Cause | Plain language | Likely meaning when frequent |
|---|---|---|
| INITIAL_COORDS | Could not generate starting coordinates that fit the distance limits. | Restraints inconsistent with the molecule (template distances impossible, wrong mapping, cis/trans conflict). |
| FIRST_MINIMIZATION | The first fit to the distance limits did not converge. | Same as above; conflicting restraints. |
| CHECK_TETRAHEDRAL_CENTERS | An sp3 centre came out flattened or inverted. | Strained rings or restraints squeezing a centre. |
| CHECK_CHIRAL_CENTERS | A stereocentre came out with the wrong handedness. | Stereo mismatch between template and design (D/L), bad atom mapping; also more frequent for large molecules. |
| MINIMIZE_FOURTH_DIMENSION | Removing the 4th dimension failed. | Restraints only satisfiable in 4D, i.e. geometric inconsistency. |
| ETK_MINIMIZATION | Torsion-preference refinement failed. | Torsion preferences fight restraints; macrocycle strain. |
| FINAL_CHIRAL_BOUNDS | Final chiral volumes out of bounds. | Stereo inconsistency or strain. |
| FINAL_CENTER_IN_VOLUME | Final centre-in-volume check failed. | Distorted centres; strain. |
| LINEAR_DOUBLE_BOND | A double bond end became linear. | Strain around a double bond. |
| BAD_DOUBLE_BOND_STEREO | E/Z came out wrong. | Double-bond stereo conflicts with restraints. |
| CHECK_CHIRAL_CENTERS2 | Second chirality check failed. | As CHECK_CHIRAL_CENTERS. |
| EXCEEDED_TIMEOUT | The per-call time limit was reached. | Molecule too large or restraints too hard; raise the timeout or use local rebuild. |
| BOUNDS_INCONSISTENT *(synthetic)* | Restraints rejected before sampling. | Template distances impossible for this molecule (check pre-flight conflicts). |

**Hint rules.** Hints are computed server-side in `summary.hints`, from each cause's share of all attempts:

- `INITIAL_COORDS + FIRST_MINIMIZATION + MINIMIZE_FOURTH_DIMENSION` above 50% → *restraints inconsistent*;
- chirality causes above 30% → *stereo mismatch or size effect*;
- `EXCEEDED_TIMEOUT` or `WALL_TIMEOUT` on most calls → *increase the timeout or switch mode*;
- `BOUNDS_INCONSISTENT` → *impossible restraints*.

### 7.4 Debug mode (`debug_per_attempt`)

- **What it does.** Each attempt is replaced by single-iteration calls (`maxIterations=1`, seeds
  `seed, seed+1, …`), up to `debug_max_calls` calls per job. Then the normal calls resume. Each record
  carries the single failure cause of that attempt (`stage = "debug_attempt"`). Only used when one
  conformer is requested.
- **Cost (measured in PR 4, unloaded host).** The bounds matrix is not the problem; each attempt is.

  | Molecule | One single-iteration call | Bounds matrix alone |
  |---|---|---|
  | 20-mer, 328 atoms | ~15 s | 0.47 s |
  | 30-mer, 500 atoms | ~38 s | 1.6 s |

  - Rebuilding the bounds matrix (and smoothing it) is only about 3–4% of a call.
  - Every debug call is a full ETKDG attempt, so the default `debug_max_calls` is **20**, not 200.
  - The option sits in the Advanced section with a warning.
- **It does not replay a production run.** RDKit's internal random stream differs from a single call with
  `maxIterations=N`. Debug runs explain failure modes; they do not reproduce a given run.
- **No progress callback.** The Python API has none (§1.6), so the ticker thread remains the live
  mechanism.

---

## 8. API changes

All responses keep the `{status, data, meta}` shape. Every change is additive, and requests without
options use the defaults.

| Endpoint | Change |
|---|---|
| `POST /api/core/molecules/generate_conformer` | Accepts an optional `embedding_options` object (§3) and `preset`. The legacy `embed_params` is still accepted, through the adapter. Invalid options → 400 with `data.errors`, before any session or job is created. No `embed_params` default is injected any more (prerequisite of Q16). |
| `POST /api/core/molecules/generate_3d_from_template` | Same as above, plus `embedding_options.template.*`. |
| `POST /api/core/molecules/template_mapping_report` | Accepts an optional `embedding_options`. The response gains `rebuild_plan` (residue actions and reasons; fragments with ranges, anchors, caps and crosslinks; the mode that will be used) and `preflight` (bounds conflicts, cis bonds, resolved `force_trans_amides`). Existing keys are unchanged. |
| **New** `GET /api/core/molecules/embedding_options/schema` | Returns `{schema_version, json_schema, defaults: {no_template, global_restrained, local_rebuild}, presets, failure_causes: [{code, label, explanation, hint}], rdkit: {version, has_timeout, has_exceeded_timeout_cause}}`. Cacheable, with ETag = schema_version + RDKit version. |
| **New, optional** `POST /api/core/molecules/embedding_options/validate` (Q10) | Returns the resolved options, `sources` and any errors, without starting a job. |
| **New** `GET /api/core/molecules/conformer_jobs/<job_id>/embed_log` | Returns the full log as JSON. `?since_seq=N` returns only newer entries (for live polling). `?download=1` adds `Content-Disposition: attachment; filename=pepedit-embed-log-<job_id>.json`. Same session ownership check as `get_conformer_job` (404 on mismatch). |
| `GET /api/core/molecules/conformer_jobs/<job_id>` | `serialize_job` adds `embed_log_summary` (PR 4) and `embedding_options` = the options **actually used by the worker** (`{mode, options, fingerprint, sources}`, from the log header; PR 5). `progress.raw` keeps every former key (including `mode` = `coordmap`/`no_coordmap`) and gains `pipeline_mode`, `fragment_id`, `iteration`, `call_seq`, `outcome`, `synthetic_cause` and `failure_counts_last` (PR 4). |
| `DELETE …/conformer_jobs[/<id>]` | Also deletes the matching `conformer_job_logs` documents. |

**Celery tasks:**

- pass `embedding_options` through to the services;
- create the `EmbedLog` with a Mongo sink, `ConformerJobLogSink.append(entry)`, throttled to at most
  4 writes per second and flushed at the end;
- write `embed_log_summary` on both success and failure. The failure path is exactly where the log
  matters, including `SoftTimeLimitExceeded`, so the log is flushed in the `except` block.

---

## 9. Frontend changes (pp-editor)

1. **`useEmbeddingOptionsSchema` hook.** Fetches the schema endpoint once and caches it in memory and in
   `sessionStorage`, keyed by ETag.
2. **`EmbeddingOptionsDialog`.**
   - **Placement.** The Generate 3D header (`PeptideEditorMain.jsx` ~L2550–2630) is a compact, wrapping
     toolbar with no room for an inline form. It gets a small gear `IconButton` with a `Tooltip`
     ("3D generation options"), plus a "custom" dot badge when values differ from the preset.
   - **Container.** The button opens an MUI `Dialog` (`maxWidth="sm"`, `fullWidth`, scrollable content),
     which also works on mobile, where the design sidebar is hidden.
   - **Form.** Uses react-hook-form, with values persisted in `localStorage`.
   - **Visible fields:** preset selector, template mode (only when a scaffold is enabled), flank size,
     number of fragment conformers, timeout.
   - **Sections:** compact MUI `Accordion`s with 12–13 px text, in the same style as
     `OutputContainer.jsx` ~L359–438. One accordion per group (RDKit embedding, template, minimisation,
     logging); the "Advanced" fields (`x-advanced`) sit in a nested accordion, collapsed by default.
   - **Rendering (decision Q12): in-house renderer, no `@rjsf/mui`.**
     - **Why.** The app already has the needed pattern: RHF `Controller` + compact MUI fields
       (`size="small"`, outlined), a label above the field with a help-icon `Tooltip` (`FieldLabel` in
       `pages/admin/components/MoleculeSettingForms/Forms.jsx` ~L29–105), and errors as `helperText`.
       `@rjsf/mui` would need custom field/object templates to match this, a custom widget for
       `attempt_schedule`, and custom grouping for the Advanced section. It would also add RJSF + AJV to
       the bundle. All of that for a single fixed form.
     - **Components.**
       - `SchemaField`: enum → `Select`, boolean → `Switch`, number → `TextField type=number` with
         min/max, a unit `InputAdornment`, and help from the schema `description` in the label tooltip.
       - `SchemaSection`.
       - `AttemptScheduleField`: an editable list of (ratio, attempts) rows.
       - About 250–300 lines in total. `FieldLabel` is promoted to a shared component.
     - **Server errors.** Validation errors (`data.errors[].path`) are mapped onto fields with RHF
       `setError`.
   - **Buttons:** "Reset to preset", "Cancel", "Save".
3. **`useGenerate3D` and `conformerJobsApi.startConformerJob`.** Send `embedding_options`, but omit it when
   it equals the defaults, so payloads stay small and older servers keep working.
4. **Live progress.**
   - `useConformerJob` already polls every 250 ms. It is extended to read `progress.raw.mode`,
     `fragment_id`, `iteration` and `failure_counts_last`.
   - While a job is running, it also polls `embed_log?since_seq=` every second and appends the new entries.
5. **`EmbeddingLogDialog`.**
   - **Placement.** A dedicated MUI `Dialog` (`maxWidth="md"`). `JobDetailsDialog` is a small `sm`
     name/description editor and stays as it is.
   - **Opened from:** a "Log" icon on each `ConformerJobsPanel` row, and from the live progress area while
     a job runs. It contains:
   - a summary card: mode, outcome, elapsed time, fallbacks, and hints shown as MUI `Alert`s;
   - a table grouped by iteration, then fragment, with columns: range, conformers obtained/requested,
     time, outcome, and cause chips with counts;
   - tooltips on the cause chips with the glossary explanation and hint;
   - validation results (pass/warn/fail icons), and cap and crosslink notices;
   - a **Download JSON** button (`?download=1`).
6. **`TemplateMappingSummary` and `TemplateSequence`.**
   - Show the `rebuild_plan` per residue (keep / rebuild side chain / rebuild / unmapped), with the
     reasons in the tooltip.
   - Show pre-flight conflicts as warnings next to the existing issues.
7. **Tests (Vitest):**
   - form rendering from the schema;
   - payload omitted when equal to the defaults;
   - log panel rendering from a fixture log;
   - download link URL.

*As delivered (PR 10, pp-editor `fff099c`):*

- The two explicit-only switches (Q19, Q21) are handled by **client defaults**: the form shows
  `template_mode` = `endpoint_modes.generate_3d_from_template` (today `global_restrained`) and
  `fallback_to_local_rebuild` = false, i.e. what the server does without them. The payload is the
  diff from those defaults (plus the preset baseline), so picking local rebuild or the fallback always
  sends them; picking the server's behaviour sends nothing. When PR 13 changes `endpoint_modes`, the
  form follows without a frontend change.
- Stored settings hold only `{preset, <changed fields>}`, so later server default changes reach users.
  The payload is recomputed against the live schema at each Generate 3D and filtered by the
  endpoint's modes (`x-modes`): no-template jobs never carry `template.*` / `minimization.*`.
- The preset selector hides `custom` (the server resolves it like `default`); the "custom" badge
  marks values that differ from the chosen preset. Switching preset keeps the user's own changes.
- Fields are hidden when none of the active modes uses them: no template → `no_template`; mode B →
  B (+ A when the fallback is on); mode A → A + B (plan routing can fall back to B).
- Save validates the full (unfiltered) payload through `POST …/embedding_options/validate` with the
  current context's `endpoint`; 404/5xx or a network error saves anyway (job creation validates again).
- Collapsed accordions unmount their fields (`unmountOnExit`); RHF keeps the values. Server errors
  reopen the accordion that holds the field.

*As delivered (PR 11, pp-editor `99eb845`):*

- `useEmbedLog` (full fetch, then `since_seq` every second while live, one final fetch) is used by
  `useConformerJob` only once the job is `running`, with the first live fetch after one interval, so
  short jobs cost a single request. `useConformerJob` also exposes `liveEmbedding` (from `progress.raw`;
  `failure_counts_last` is kept across ticker events) and `embedLogCounts`.
- `EmbeddingLogDialog` shows the hook's polled log only while the job is live; otherwise it fetches a
  fresh log when opened (Reload button). A canceled job can lack its summary for a while (the worker
  flushes it when the running RDKit call returns); the dialog says so.
- The call table groups by `iteration` (the attempt index, also per fragment in mode A) then fragment;
  rows aggregate the calls of one (attempt, fragment) pair.
- The API emits no `crosslink` / `cap_fallback` entries: caps come from `fragment_result.caps` and the
  rebuild plan's `synthetic_caps`; crosslink notices render only if such entries appear.
- Extra entry point: an "Embedding log" button in the 3D side Log panel.

*As delivered (PR 12, pp-editor `5586807`):*

- The mapping report request carries `embedding_options` = the Generate 3D template payload with
  `template.template_mode` always explicit (`buildMappingReportOptions`). The server resolves the plan
  as `local_rebuild`, so without it the plan would describe mode A while the job runs the endpoint's
  mode. The report waits for the options schema only when none is cached; a failed schema load sends
  no options.
- `rebuild_plan` and `preflight` are whole-peptide keys of the report. Every enabled chain's summary gets
  them; plan residues are matched to cells by `chain` = seq_idx and `index` = cell index (template
  slot = index − offset).
- `TemplateSequence`: a bar under the cell (secondary colour = full rebuild, dashed info colour = side
  chain only, grey = unmapped; none for keep). The cell tooltip adds "Local rebuild: <label> <action>
  (<reasons>)" and the atoms without template coordinates / geometry issues.
- `TemplateMappingSummary`: sections "3D generation plan" (mode with route reasons, counts and % rebuilt,
  fragments with targets and synthetic caps, plan errors/warnings) and "Pre-flight (template
  restraints)" (Q24). Plan errors count as errors only in mode A (`blocking` is mode A only). The OK
  marker becomes a button that opens the plan. Plan errors are not added to the Generate 3D blocking
  dialog (`blockingIssues` still reads `issues` only).

---

## 10. RDKit version and dependencies

- **Current situation.**
  - RDKit is not declared in `pyproject.toml`. It comes in through `pypeptdb`, whose `requirements.txt`
    lists `rdkit` without a version.
  - The API virtualenv (`~/.virtualenvs/pypept-api`) runs **2025.09.1**, which has `timeout`,
    `EXCEEDED_TIMEOUT` and strict attribute assignment.
  - The `pypept-db` virtualenv runs 2024.09.5.
- **Proposal: declare `rdkit>=2025.09`** in `pyproject.toml`. It matches what is installed and is the
  first release with `EXCEEDED_TIMEOUT` (verified: absent in 2025.03.4, present in 2025.09.1).
  - The hard floor for the features used is 2024.09 (`timeout`); `trackFailures` needs 2023.03.
  - Aligning the `pypept-db` venv/requirements to the same floor is recommended but not required, since
    the embedding code runs in the API process.
- **Graceful degradation.** The code still detects features through `capabilities.py`. Without `timeout`,
  it enforces a wall-time budget between calls and sets `timeout_enforced=false`. Without
  `EXCEEDED_TIMEOUT`, it derives `WALL_TIMEOUT`.
- **New dependencies:** none (decision Q2: no `pydantic`). No other chemistry dependency is added.

---

## 11. Implementation order (pull requests)

Each PR is self-contained, keeps the API backward compatible, and passes the existing tests.

| # | Repo | Title | Content | Behaviour change |
|---|---|---|---|---|
| 1 | api | Capabilities + RDKit pin + probe tests | `capabilities.py`; tests locking the failure-count reset, `BOUNDS_INCONSISTENT` behaviour and presence of `timeout`; pin in `pyproject.toml` | none |
| 1b | pypept-db | RDKit floor | `requirements.txt`: `rdkit>=2025.09` (Q15) | none |
| 2 | api | Benchmark harness + **baseline** | `scripts/bench_embedding.py` + benchmark set (§13); run on the current code and commit results under `bench/baseline-<date>.json` | none |
| 2b | api | **Hotfix: centre the template coordMap** | In `generate_conformer_from_template` only: translate the coordMap to its centroid before `embed_with_iterative_coordmap` (realignment already exists). Regression test on a template placed far from the origin; benchmark the template cases again. The no-template path is untouched. | template jobs: fixes the far-from-origin failure (§1.3 #15) |
| 3 | api | Options model + factory + legacy adapter | `options.py`, `params.py`; `set_parameters`/`update_parameters` become thin wrappers; equivalence tests (§6); grep test "no EmbedParameters outside params.py" | none (current values preserved) |
| 4 | api | Failure tracking + log storage | `failures.py`, `runner.py`, `schedule.py` (port of the loops); `conformer_job_logs` collection; task wiring, including log flush on failure and soft limit; `embed_log_summary` in `serialize_job` | logging only |
| 5 | api | Options and log endpoints | schema endpoint; `embed_log` endpoint (download, `since_seq`); `embedding_options` accepted on job endpoints; resolved options stored; endpoints and tasks stop injecting `{"timeout": 50}` when no `embed_params` is sent (prerequisite of Q16) | additive API |
| 6 | api | Mode B improvements + size-aware timeouts | `bounds.py`; `force_trans_amides=auto`; finite `max_iterations`/`time_budget_s` for template jobs; size-aware `timeout_s` for modes B **and C** (Q16); pre-flight in `template_mapping_report` | template jobs fail faster; large no-template jobs get longer per-call timeouts |
| 7 | api | Template full-residue model + rebuild plan | `template_model.py`, `rebuild_plan.py` (classification, windows, merge, boundary atoms, crosslinks); `rebuild_plan` in the mapping report; no embedding yet | additive report |
| 7b | api | Chemistry-based residue identity (Q17) | graph + stereo/planarity match instead of names; non-amino-acid monomers kept on a full match; cuts at link atoms | report only |
| 8 | api | Fragment extraction + embedding + grafting | `fragments.py`, `graft.py`; mode A available as opt-in via `template_mode="local_rebuild"` | opt-in |
| 9 | api | Minimisation + validation | `minimize.py`, `validate.py`; validation in `result_ref`; A↔B fallbacks | opt-in |
| 10 | front | Options dialog | schema hook, shared `FieldLabel`, `SchemaField`/`SchemaSection`/`AttemptScheduleField`, `EmbeddingOptionsDialog`, payload wiring | UI |
| 11 | front | Log dialog + live counts + download | `EmbeddingLogDialog`, polling with `since_seq` | UI |
| 12 | front | Rebuild plan and pre-flight in the mapping summary | `TemplateMappingSummary`, `TemplateSequence` | UI |
| 13 | api | "After" benchmark + make `local_rebuild` the default | run §13 and attach the comparison; set the default; update `docs/architecture-and-lifecycle.md` and README | default change |
| 14 | api | Cleanup | remove the dead code (§1.3 #12), `assign_chirality_geometric` and its unused import (Q11), the demo code run at import and the heavy imports in `conformer.py` | none |

---

## 12. Test plan

All tests use small synthetic peptides built with RDKit and/or the PDB helpers already used in
`tests/test_template_threading.py`. No Mongo instance is needed: the existing fake-collection pattern is
reused, and Celery runs in eager mode via `conftest.py`.

**Baseline (before any change):**

- Command: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -q` (Celery eager mode, local Mongo).
- Result: **308 tests, 2 failures, both already failing before this work.**
  - `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine`
  - `tests/test_molecule_stereo_endpoints.py::test_stereo_apply_threonine_two_centers`
  - Both fail on the same CIP-flip assertion (`'S' == 'R'`) in the stereo endpoints, which are unrelated
    to embedding.
- Every PR must keep this baseline: no new failures.

**Capabilities and RDKit semantics (PR 1)**

- `GetFailureCounts` is reset per call (same params object, a failing call then a succeeding one).
- An impossible coordMap returns −1 with zero counts and is recorded as `BOUNDS_INCONSISTENT`.
- The cause list length and order match `EmbedFailureCauses.values`.
- `timeout` is present if and only if `has_timeout` is true.

**Options and factory (PR 3)**

- Defaults pass validation.
- Out-of-range values and unknown keys produce errors with their paths.
- Presets change only their own fields.
- The legacy adapter maps every key; ignored keys are logged.
- `build_embed_params` sets every field. This is checked against the full attribute list of
  `EmbedParameters`, with non-option attributes whitelisted.
- The fingerprint does not depend on key order and excludes the seed.
- The JSON schema accepts the defaults and every preset.
- **Equivalence:** with a fixed seed, the legacy and new paths give identical coordinates (no-template
  with and without SS constraints; template mode B with coordMap).
- `trackFailures` on or off gives identical coordinates.

**Failure log (PR 4/5)**

- One entry per Embed* call, both in the iterative loops and in fragments.
- `partial` outcome with `EmbedMultipleConfs`.
- The log is flushed on exception and on a simulated `SoftTimeLimitExceeded`.
- Entry cap and truncation.
- `embed_log` endpoint: 404 on ownership mismatch, `since_seq`, download headers.
- `serialize_job` keeps all its existing keys.

**Rebuild plan (PR 7)**

- Classification of:
  - identity change, N-methylation, D/L change, Pro↔Ala, β-amino acid;
  - masked and unresolved slots;
  - backbone-only template (→ `rebuild_sidechain`);
  - unmapped tails.
- Windows:
  - k = 0, 1, 2, 3, clipped at the termini;
  - merge on overlap and on a one-residue gap, but not on a two-residue gap;
  - transitive merge;
  - circular chains.
- Boundary atoms: N-side C/O/CA; C-side N/CA, plus CD for Pro and the N-methyl carbon.
- Cap fallback when the neighbour is unresolved or not an amino acid, with a log entry.
- Crosslinks:
  - disulfide to a kept residue (anchored path);
  - crosslink between two rebuilt residues (merged);
  - head-to-tail;
  - new link incompatible with the template (flagged).

**Fragments (PR 8)**

- The extracted fragment sanitises, has the right H counts and formal charges, and the
  `frag_to_full`/`full_to_frag` round trip holds.
- The anchors match the expected set for each `anchor_atom_set`. The edited residue's backbone is included
  only when it is unchanged.
- Grafting: after a rigid move and alignment, grafted coordinates are within 1e-6 Å of the source.
- Anchor RMSD stays below the threshold in an ideal case.
- Scoring prefers a clash-free candidate over an injected clashing one.

**Minimisation and validation (PR 9)**

- MMFF path.
- UFF fallback, using a residue containing an element without MMFF parameters (e.g. a B- or
  Se-containing monomer).
- Position restraints keep template atoms within tolerance + ε.
- The stereo check detects an inverted centre (mirrored residue).
- The omega check detects an injected cis bond.
- The clash check detects an injected overlap.
- Every check is recorded in the log.

**End-to-end (PR 8–9, marked `slow`)**

- Template: an embedded 12-mer.
- Mutate residue 6 (Ala→Phe) and run mode A.
- Expected: kept-atom RMSD below 0.3 Å, all validations pass, and runtime much lower than mode B.

---

## 13. Benchmark plan

`scripts/bench_embedding.py` is a CLI that writes JSON and a Markdown table. It runs in-process, without
Celery. It reads the monomer library from the local `pepedit` Mongo (reachable at `localhost:27017` in
the dev environment), with an SDF fixture as a fallback (Q13).

**Peptide set.** Linear peptides of 10, 20, 30 and 40 residues. Every length includes all of these
features:

| Feature | How it is introduced |
|---|---|
| cis-Pro | X-Pro bond with ω ≈ 0° in the template |
| D-residue | e.g. `dA` / `dF` |
| N-methylated residue | e.g. `meA` / `meL` (PEP-EDIT symbols to confirm) |
| Non-canonical side chain | e.g. `Nle`, `Aib`, or a library monomer |
| Disulfide | `C(1,3)`…`C(1,3)` BILN crosslink, from i to i+5 (10-mer) up to i to i+20 (40-mer) |

**Templates.**

1. *Self-templates:* embed the parent sequence once with a fixed seed. Then create designed sequences by
   mutating 1, 3 and 5 residues at fixed positions: middle, near a terminus, and an adjacent pair.
2. Templates are generated both with and without the cis-Pro, to exercise `force_trans_amides=auto`.
3. *Real PDB entries* (Q13), starting with **8FLQ chain P**: PTH(1–34) bound to PTH1R/Gs (cryo-EM).
   - Sequence `SVSEIQLMHNLGKHLNSMERVEWLRKKLQDVHNF`, mapped 1:1 onto chain P.
   - Residues 1–32 are observed and 33–34 unresolved (REMARK 465). Biopython also reports a chain
     discontinuity.
   - Reported as very slow or failing with the current code.
   - Scenarios:
     - native sequence (no edit);
     - 1, 3 and 5 point mutations;
     - one D-residue, one N-methylated residue, and one non-canonical side chain.
   - More entries can be added to `scripts/bench_data/pdb_cases.json`.

The PDB is fetched through the production parser (`structures.parse_pdb_file`), with only its storage
step (`handle_template_upload`) replaced by an in-memory version, so the benchmark writes nothing to the
shared `scaffolds` collection or the scaffold folder.

**Runs.** 5 seeds per scenario, with worker-like settings (1 thread).

| Code path | Scenarios |
|---|---|
| Before (baseline, PR 2) | current no-template path; current template path (global coordMap, legacy 90-attempt schedule) |
| After | mode C (should match the baseline); mode B with coordMap; mode B with bounds_tolerance; mode A with k = 1, 2, 3 and each anchor set; presets fast, default and thorough |

**Metrics**

- Wall time: total, embedding only, and minimisation.
- Success rate: job success, and success on the first call.
- Number of embed calls per job, and failure counts by cause.
- RMSD to the template, over kept heavy atoms and over the backbone.
- Validation pass rate.
- Maximum displacement of restrained atoms.
- Peak memory (RSS).

**Proposed acceptance targets** (Q14):

- **Mode A (default settings):** at least 95% success, kept-backbone RMSD below 0.5 Å, and a median time
  at most 20% of the baseline for 30- and 40-mers.
- **Mode B:** no job exceeds `time_budget_s`.
- **Mode C:** identical to the baseline, within noise.

---

## 14. Risks

| Risk | Mitigation |
|---|---|
| Atom and residue names differ between the template (CCD) and the design (PEP-EDIT library) for non-standard residues | Names are not used to decide (Q17): graph match + stereo/planarity checks; a mismatch rebuilds the side chain (`sidechain_changed`, `stereo_changed`, `geometry_changed`) |
| Fragment extraction breaks sanitisation (aromatic rings cut, odd valences in exotic monomers) | Cut only at backbone bonds and explicit crosslinks, never inside rings; fall back to synthetic caps; smoke test over the whole monomer library |
| Grafted coordinates are inconsistent with their neighbours (long bonds at junctions) | Junction atoms are anchors present on both sides; bond-length check at junctions after grafting; restrained minimisation |
| Final minimisation distorts kept residues | Flat-bottom position restraints on all template heavy atoms; fidelity check |
| Mode C behaviour drifts during the options refactor | Seed-locked equivalence tests (PR 3), merged before any other change |
| `timeout` is not honoured on an old production RDKit | Pin `rdkit>=2025.09` (installed: 2025.09.1); `timeout_enforced` flag; budget checked between calls |
| Mongo write load from per-call logging (250 ms polling + `$push`) | Throttled sink, entry cap, only the summary in the job document |
| A Celery hard kill loses the log | Flush on `SoftTimeLimitExceeded`; `time_budget_s` below the soft limit |
| Hydrogen naming or ordering differs from the current pipeline in mode A (`AddHs` on the heavy skeleton) | `fix_hydrogen_atom_names`, as today; SDF/PDB output tests (`tests/test_sdf_output.py`) |
| Large edits make mode A degenerate into many merged windows, i.e. the whole molecule | `max_rebuild_fraction` routes such jobs to mode B |

---

## 15. Open questions

None: every question from rounds 1 and 2 is resolved (see the decision tables at the top).

Q16 (no-template default timeout) is resolved: size-aware, implemented in PR 6 (see *Decision taken (round 3)*).

The PR 13 question raised with Q21 (default mode by peptide length) is resolved by Q26: plain
`local_rebuild`, no length switch.

---

## 16. Deviations recorded during implementation

Moved from `status.md` after PR 10 (the status keeps only the items that still affect upcoming steps).

- PR 3:
  - `set_parameters` / `update_parameters` were **removed** rather than wrapped (no other user).
  - `assign_chirality_geometric`, `embed_from_scaffold_mappings` and the demo code run at import were
    also removed early (Q11 verified).
  - A `num_conformers` option carries the legacy `num_confs`.
  - The legacy `track_failures` / `verbose` keys are reported as notices and ignored.
- PR 4: `debug_max_calls` default lowered from 200 to 20, because each single-iteration call is a full
  attempt: about 15 s for a 20-mer and 38 s for a 30-mer.
- PR 6: mode B sets `enforce_chirality=False` and checks stereo after embedding instead
  (`template.reject_stereo_mismatch=True`, `validate.py`). RDKit enforcement made long restrained jobs fail
  on `CHECK_CHIRAL_CENTERS2`.
- PR 6: coordMap stays the default `restraint_mode`. `bounds_tolerance` gives an RMSD of about
  1.3–1.6 Å, because its bounds are soft and mirror-symmetric.
- Until PR 13, `embedding_options_service.ENDPOINT_MODES` mapped the template endpoint to
  `global_restrained` and mode A ran only on an explicit `template.template_mode="local_rebuild"` (Q19).
  PR 13 made `local_rebuild` the default (Q26).
- PR 13 (benchmark-driven fixes, details in [`bench/comparison-pr13.md`](bench/comparison-pr13.md)):
  - mode A defaults changed: `timeout_s` size-aware (was 10 s, Q27) and `enforce_chirality = false`
    (was true; stereo checked after embedding, as mode B since PR 6);
  - fully anchored sp2 centres are planarised before fragment embedding (`planarize_trigonal_anchors`,
    notice `anchors_planarized`): template noise made ETKDG's planarity check reject every attempt;
  - the B → A fallback forces `template_mode = "local_rebuild"` in its own options (an explicit B
    request routed its plan back to B);
  - `run_embed_call` drops the `-1` id of a timed-out `EmbedMultipleConfs`;
  - the benchmark CLI gained `--scenarios` / `--embedding-options` (named `embedding_options` sets).
- PR 7 (details in plan §2.1 and the *As delivered* notes of §4.2 and §4.4):
  - `FragmentSpec` holds `chains` plus **global** residue indices (monomer index), so windows can span
    chains.
  - `classify_residues` takes `ChainMapping`s and `backbone_by_chain`; `merge_windows` takes `units`.
  - `synthetic_caps` entries are dicts.
  - Residue-name aliases come from an explicit table, not MODRES (dropped by standardisation) or gemmi
    parents (DAL/AIB/MAA → ALA).
  - Extra crosslink status `new`: a link between two fixed atoms that the template lacks rebuilds both
    ends.
  - `blocking` is set only when the plan routes to `local_rebuild`.
  - A missing terminal OXT gives `rebuild_sidechain`.
- PR 7b (Q17, plan §4.2 and §4.4 *As delivered (PR 7b)*):
  - Residue and atom names no longer decide anything. Identity comes from a graph match plus
    stereocentre and planarity checks against the template.
  - The reasons `identity_changed` and `atom_match_failed` are gone. A changed side chain with an
    unchanged backbone class is now `rebuild_sidechain` (`missing_atoms`, `extra_template_atoms`,
    `sidechain_changed`, `stereo_changed`, `geometry_changed`) instead of `rebuild_full`. The anchors are
    the same as before (backbone kept).
  - Non-amino-acid monomers can be `keep`.
  - Cuts are made at link atoms (`n_link`/`c_link`), which replace `n_neighbours`.
  - The template's D/L and the `backbone_cb` anchors use the bond graph, not atom names.
  - `template_mapping_report` always computes the plan. On an exception it sets
    `rebuild_plan: null` + `rebuild_plan_error`, so the mapping report stays usable.

- PR 8 (plan §2.1 *as delivered*, Q18–Q20):
  - Synthetic ACE/NME caps are built from the neighbour's **real** link atoms (C/O/CA, N/CA[/CD]) without
    anchors, not from new atoms: exact acetyl / N-methyl amide for amino acids, and chiral parity kept
    for other links. Cap dicts in the plan gain `atoms` (labels in `to_dict` and warnings).
  - Placement uses an in-house Kabsch (`graft.kabsch_transform`) instead of `AlignMol`; with < 3
    anchors the conformer is only translated back from the centred frame.
  - `score_in_context` takes a `GraftContext` (placed atoms, topological distances, radii) and also
    rejects candidates that invert a stereocentre among the grafted atoms or their neighbours
    (penalty 1e6, `FragmentRebuildError(reason="stereo_mismatch")` if all do). `energy` is `None` until
    PR 9: score = 100·clash + anchor RMSD.
  - Fragments use template-consistent bounds (`template.template_bounds`, skipped with a cis template).
  - Mode A logs a fallback when routed to B, with a `fallback_options` notice (B's resolved
    embedding); the log header and the job's stored `embedding_options` stay mode A's.
- PR 9 (plan §2.1 *as delivered*, Q21, Q22):
  - B → A runs only when the client sends `template.fallback_to_local_rebuild = true` (Q21); the log
    header stays mode B's. Validation is attached to mode A results only; mode B output is unchanged.
  - MMFF uses a distance-dependent dielectric (ε = 4r) and a 9 Å non-bonded list for both the context
    and the final minimisation (speed: the full pair list cost ~30 % more for the same energy).
  - Minimisation stops on an energy plateau (< 0.5 kcal/mol per 50 iterations): RDKit's force criterion
    is rarely met with the flat-bottom restraints, and its energy criterion can fire on a stalled line
    search (8FLQ mut3: "converged" at 50 iterations, 230 kcal/mol too high). `MinimizationResult.stop`
    records why.
  - Context energy: placed atoms within **6 Å** (not the whole molecule) of any candidate's grafted
    atoms; 8 Å doubled the scoring time (~19 s on 8FLQ mut3) for the same choices.
  - `CheckResult.severity` is the outcome (`info` when passed); `passed` is false on a warning too.
    `validation` in the result is `{passed, round, checks}`.
  - Omega: a bond is compared with the template only when its four atoms are restrained template atoms;
    otherwise trans is expected within `omega_tolerance_deg` (cis on a tertiary N = warning).
  - With `warn`, a fragment whose candidates all invert a stereocentre is grafted anyway; validation
    then reports it. Embedding failures still fail (`warn` cannot produce a structure).
  - `add_hydrogens_with_coords` was not added: `add_hydrogens_like` (PR 8) already does it.
  - The prototype helpers stay in the local, untracked `app/lib/conformer_test.py`; `minimize.py` has
    its own versions.

### PR 14

- Besides the five helpers named in §1.3 #12, PR 14 also removed other dead names in `conformer.py`:
  `_resolve_pdb_source`, `_get_overlap_match_lengths`, `translate_fragment_inplace`, `write_pdb`,
  the `Template` / `TemplateSpec` dataclasses and `pdb_ref` (the last three were imported by
  `pypept_service` but never used there). It also removed the unused imports (`datetime`, `threading`,
  `time`, `deepcopy`, `DistanceGeometry`, `UFFGetMoleculeForceField`, `AllChem`, `Path`, `Config`).
  The module went from 1039 to 683 lines.
- Importing `app.lib.conformer` no longer loads `matplotlib`, `requests` or `app.prototypes`. `click`
  is still loaded, but through Flask (`app/__init__.py` → `flask.cli`), not through this module.
- The untracked prototype `app/lib/conformer_test.py` does not import `app.lib.conformer` and is
  unaffected.

