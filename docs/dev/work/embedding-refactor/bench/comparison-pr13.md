# Embedding benchmark comparison — PR 13 ("after")

Result files (all on the same 32-core host, 16 runs in parallel, 1800 s wall limit, 1 RDKit thread per run):

| Label | File | Commit | What it runs |
|---|---|---|---|
| `baseline` | [baseline-2026-11-13.md](baseline-2026-11-13.md) | `6704d87` | code before the refactor (legacy `embed_params`) |
| `after-pr6` | [after-pr6-2026-11-13.md](after-pr6-2026-11-13.md), [after-pr6-stereo-check-2026-11-16.md](after-pr6-stereo-check-2026-11-16.md) | `2cea8ac`, `1cb2d73` | mode C, mode B (default then) |
| `after-pr13` | [after-pr13-2026-11-19.md](after-pr13-2026-11-19.md) | `b777148` | scenarios `C`, `B-coordmap`, `A-default` (mode A as delivered in PR 9), 3 seeds |
| `after-pr13-q27` | [after-pr13-q27-2026-11-19.md](after-pr13-q27-2026-11-19.md) | `6a5c106` | `A-default` after Q27 (adaptive conformer count, size-aware timeout), 3 seeds |
| `after-pr13-sweep` | [after-pr13-sweep-2026-11-19.md](after-pr13-sweep-2026-11-19.md) | `6a5c106` | §13 sweep: A with k = 1–3 × anchor sets, presets; B bounds_tolerance and presets; 5 cases, 2 seeds |
| `after-pr13-final` | [after-pr13-final-2026-11-20.md](after-pr13-final-2026-11-20.md) | `c8f3481` | `A-default` with the planarity and chirality fixes and Q28, 3 seeds |

Scenario options are listed in each result file. `A-*` scenarios send `embedding.num_threads = 1` (the
mode A default, half the cores, would oversubscribe the host with 16 parallel runs).

## Summary

| Template runs (28 cases × 3 seeds) | Successes | Kept-heavy RMSD (median of cases) |
|---|---|---|
| Baseline (legacy global coordMap) | 55/84 | 0.9–2.7 Å |
| Mode B (`B-coordmap`, PR 13 code) | 81/84 | 0.67–2.56 Å |
| Mode A as delivered in PR 9 | 48/84 | 0.16–0.31 Å |
| Mode A + Q27 | 71/84 | 0.16–0.31 Å |
| **Mode A final (template default)** | **84/84** | **0.16–0.30 Å** |

Mode A final: 0 clashes and 0 stereo mismatches on every case; validation passes on all 84 runs, 7 of them
with an ω warning on the amide before N-methyl-Leu (Q28).

## Acceptance targets (Q14)

| Target | Result |
|---|---|
| Mode A (default settings): ≥ 95% success | **Met**: 84/84 (100%) |
| Mode A: kept-backbone RMSD < 0.5 Å | **Met**: kept-heavy RMSD 0.16–0.30 Å (backbone ≈ 0.2 Å) |
| Mode A: median time ≤ 20% of the baseline for 30- and 40-mers | **Met for the 40-mers and 8FLQ** (1–5%) and the 30-mer natives (10–21%). **Not met for edited 30-mers** (26–198%): their baseline is fast (40–308 s) and A rebuilds a disulfide-loop fragment of up to 200 atoms |
| Mode B: no job exceeds `time_budget_s` (1500 s) | **Met**: max 1484 s (`L40-native-tpltrans`, failed). B fails 3/84 runs, all 30/40-mers |
| Mode C: identical to the baseline, within noise | **Met** for 10–30-mers. 40-mers differ by design (size-aware timeout, Q16): 0/12 → 12/12 |

**Known cost of mode A:** short peptides with 3–5 edits are slower than mode B (L10 27–32 s vs 2–3 s,
L20 43–82 s vs 23–86 s). The disulfide loop pulls the whole peptide into one fragment, embedded with 10
conformers and scored in context; B embeds one conformer. Not a correctness issue; a possible follow-up
is fewer fragment conformers when the fragment is most of the molecule.

## Root causes found and fixed in PR 13

1. `EmbedMultipleConfs` returns `[-1]` and adds no conformer when it times out; `run_embed_call` passed
   the -1 on (`Bad Conformer Id`). Fixed in `b777148`.
2. One timeout covers all the conformers of a call, and RDKit drops them all when it expires: a
   148-atom fragment needs ~45 s for 10 conformers, the mode A timeout was 10 s. Q27 (`6a5c106`):
   size-aware timeout, and half as many conformers after an empty attempt.
3. Template noise leaves fully anchored carbonyl carbons 0.01–0.07 Å pyramidal. ETKDG cannot move
   coordMap atoms, and its planarity check after the ETK stage rejected every attempt
   (`ETK_MINIMIZATION` ×1000), even for a 2-residue fragment. These centres are now moved onto their
   neighbours' plane before embedding (`c8f3481`, notice `anchors_planarized`).
4. RDKit's chirality enforcement rejected every attempt on ~200-atom fragments with a D-residue
   (`FINAL_CHIRAL_BOUNDS`, 0 conformers in 120 s; 10/10 in 31–37 s without it). Mode A now checks stereo
   after embedding, like mode B since PR 6 (`c8f3481`).
5. An N-methylated residue on a helical NH template backbone strains the preceding amide to ω ≈ 148°.
   Q28: a non-planar tertiary amide is a validation warning, not an error (`c8f3481`).
6. The B → A fallback resolved its options with the client's explicit `template_mode =
   "global_restrained"`, so the plan routed straight back to B (`6a5c106`).

## Sweep (§13 scenarios)

On commit `6a5c106` (before fixes 3–5), so the A failures there are the kinds fixed later. The
default (`k = 2`, `backbone`) is among the A settings at 10/10, with fidelity equal to the others
(≈ 0.21 Å); `k = 3` and `thorough` cost up to 2× the time for no gain, and `fast` failed 2/10. The
defaults stay. In mode B, `bounds_tolerance` gives poor fidelity (backbone RMSD 2.7 Å) and is slower
than coordMap; `B-fast` fails 4/10.


| Scenario | Successes | Median time range (s) | Max time (s) | Kept-heavy RMSD (Å) | Backbone RMSD (Å) |
|---|---|---|---|---|---|
| `A-k1-backbone` | 7/10 | 20–54 | 58 | 0.21 | 0.24 |
| `A-k1-backbone_cb` | 9/10 | 20–38 | 39 | 0.21 | 0.21 |
| `A-k1-flank_heavy` | 10/10 | 19–47 | 51 | 0.21 | 0.24 |
| `A-k2-backbone` | 10/10 | 21–75 | 77 | 0.21 | 0.23 |
| `A-k2-backbone_cb` | 10/10 | 21–74 | 75 | 0.21 | 0.24 |
| `A-k2-flank_heavy` | 9/10 | 22–98 | 104 | 0.21 | 0.25 |
| `A-k3-backbone` | 10/10 | 38–124 | 134 | 0.21 | 0.21 |
| `A-k3-backbone_cb` | 10/10 | 26–121 | 130 | 0.22 | 0.20 |
| `A-k3-flank_heavy` | 7/10 | 24–139 | 141 | 0.26 | 0.21 |
| `A-fast` | 8/10 | 18–24 | 26 | 0.25 | 0.23 |
| `A-thorough` | 10/10 | 84–193 | 200 | 0.21 | 0.20 |
| `B-bounds` | 8/10 | 125–1119 | 1231 | 5.35 | 2.70 |
| `B-fast` | 6/10 | 57–767 | 799 | 1.99 | 0.00 |
| `B-thorough` | 10/10 | 57–457 | 798 | 2.04 | 0.00 |

## Per case

### Template cases

Cells: successes/runs, median time (s). RMSD: median kept-heavy-atom RMSD to the template (Å).

| Case | Baseline | After PR 6 (B) | PR 13 B-coordmap | PR 13 A (first run) | PR 13 A (final) | A final / baseline time | RMSD B | RMSD A final |
|---|---|---|---|---|---|---|---|---|
| `L10-native-tpltrans` | 3/3, 2 | – | 3/3, 2 | 3/3, 1 | 3/3, 1 | 40% | 1.75 | 0.16 |
| `L10-native-tplcis` | 3/3, 2 | – | 3/3, 2 | 3/3, 1 | 3/3, 1 | 63% | 1.97 | 0.20 |
| `L10-mut1-tpltrans` | 3/3, 2 | – | 3/3, 2 | 3/3, 11 | 3/3, 7 | 394% | 1.05 | 0.17 |
| `L10-mut3-tpltrans` | 3/3, 2 | – | 3/3, 2 | 0/3, 32 | 3/3, 27 | 1789% | 2.52 | 0.22 |
| `L10-mut3-tplcis` | 3/3, 1 | – | 3/3, 2 | 0/3, 32 | 3/3, 28 | 1900% | 1.40 | 0.23 |
| `L10-mut5-tpltrans` | 3/3, 2 | – | 3/3, 3 | 0/3, 32 | 3/3, 32 | 1535% | 0.67 | 0.21 |
| `L20-native-tpltrans` | 3/3, 21 | – | 3/3, 17 | 3/3, 4 | 3/3, 4 | 18% | 1.67 | 0.20 |
| `L20-native-tplcis` | 3/3, 22 | – | 3/3, 24 | 3/3, 4 | 3/3, 3 | 15% | 1.78 | 0.19 |
| `L20-mut1-tpltrans` | 3/3, 18 | – | 3/3, 33 | 3/3, 10 | 3/3, 10 | 54% | 1.81 | 0.20 |
| `L20-mut3-tpltrans` | 3/3, 45 | – | 3/3, 86 | 0/3, 32 | 3/3, 44 | 98% | 2.18 | 0.21 |
| `L20-mut3-tplcis` | 3/3, 31 | – | 3/3, 23 | 0/3, 34 | 3/3, 43 | 141% | 2.18 | 0.22 |
| `L20-mut5-tpltrans` | 3/3, 37 | – | 3/3, 34 | 0/3, 33 | 3/3, 82 | 220% | 2.19 | 0.22 |
| `L30-native-tpltrans` | 3/3, 85 | 3/3, 86 | 3/3, 48 | 3/3, 9 | 3/3, 8 | 10% | 2.08 | 0.20 |
| `L30-native-tplcis` | 3/3, 47 | 2/3, 156 | 2/3, 88 | 3/3, 11 | 3/3, 10 | 21% | 2.38 | 0.23 |
| `L30-mut1-tpltrans` | 3/3, 40 | 3/3, 70 | 3/3, 41 | 3/3, 14 | 3/3, 14 | 35% | 1.74 | 0.20 |
| `L30-mut3-tpltrans` | 3/3, 103 | 3/3, 148 | 3/3, 92 | 0/3, 32 | 3/3, 72 | 69% | 1.67 | 0.21 |
| `L30-mut3-tplcis` | 3/3, 308 | 3/3, 52 | 3/3, 28 | 0/3, 33 | 3/3, 79 | 26% | 2.19 | 0.23 |
| `L30-mut5-tpltrans` | 3/3, 47 | 3/3, 80 | 3/3, 43 | 0/3, 36 | 3/3, 94 | 198% | 2.16 | 0.21 |
| `L40-native-tpltrans` | 0/3, 1800 | 1/3, 1458 | 2/3, 491 | 3/3, 19 | 3/3, 19 | 1% | 2.27 | 0.20 |
| `L40-native-tplcis` | 0/3, 1800 | 1/3, 1499 | 3/3, 419 | 3/3, 17 | 3/3, 16 | 1% | 2.46 | 0.20 |
| `L40-mut1-tpltrans` | 1/3, 1800 | 1/3, 1329 | 3/3, 168 | 3/3, 22 | 3/3, 24 | 1% | 2.28 | 0.20 |
| `L40-mut3-tpltrans` | 0/3, 1800 | 3/3, 423 | 3/3, 312 | 0/3, 35 | 3/3, 69 | 4% | 2.39 | 0.20 |
| `L40-mut3-tplcis` | 0/3, 1800 | 2/3, 836 | 3/3, 110 | 0/3, 33 | 3/3, 53 | 3% | 2.56 | 0.21 |
| `L40-mut5-tpltrans` | 0/3, 1800 | 1/3, 1176 | 2/3, 816 | 0/3, 37 | 3/3, 87 | 5% | 2.44 | 0.20 |
| `8FLQ_P-native-tpl` | 0/3, 1800 | 3/3, 101 | 3/3, 67 | 3/3, 27 | 3/3, 28 | 2% | 2.13 | 0.29 |
| `8FLQ_P-mut1-tpl` | 0/3, 1800 | 3/3, 79 | 3/3, 52 | 3/3, 36 | 3/3, 33 | 2% | 2.20 | 0.29 |
| `8FLQ_P-mut3-tpl` | 0/3, 1800 | 3/3, 106 | 3/3, 60 | 3/3, 41 | 3/3, 35 | 2% | 2.10 | 0.30 |
| `8FLQ_P-mut5-tpl` | 0/3, 1800 | 3/3, 98 | 3/3, 61 | 3/3, 54 | 3/3, 43 | 2% | 2.09 | 0.30 |

### No-template cases (mode C)

| Case | Baseline | After PR 6 | PR 13 C |
|---|---|---|---|
| `L10-native-notpl` | 3/3, 3 | – | 3/3, 3 |
| `L10-mut1-notpl` | 3/3, 3 | – | 3/3, 2 |
| `L10-mut3-notpl` | 3/3, 2 | – | 3/3, 2 |
| `L10-mut5-notpl` | 3/3, 3 | – | 3/3, 3 |
| `L20-native-notpl` | 3/3, 25 | – | 3/3, 25 |
| `L20-mut1-notpl` | 3/3, 31 | – | 3/3, 31 |
| `L20-mut3-notpl` | 3/3, 24 | – | 3/3, 23 |
| `L20-mut5-notpl` | 3/3, 27 | – | 3/3, 18 |
| `L30-native-notpl` | 3/3, 175 | 3/3, 239 | 3/3, 80 |
| `L30-mut1-notpl` | 3/3, 156 | 3/3, 189 | 3/3, 67 |
| `L30-mut3-notpl` | 3/3, 297 | 3/3, 66 | 3/3, 51 |
| `L30-mut5-notpl` | 3/3, 45 | 3/3, 60 | 3/3, 43 |
| `L40-native-notpl` | 0/3, 1800 | 3/3, 314 | 3/3, 288 |
| `L40-mut1-notpl` | 0/3, 1800 | 3/3, 465 | 3/3, 269 |
| `L40-mut3-notpl` | 0/3, 1800 | 3/3, 336 | 3/3, 280 |
| `L40-mut5-notpl` | 0/3, 1800 | 3/3, 445 | 3/3, 118 |
| `8FLQ_P-native-notpl` | 3/3, 160 | 3/3, 74 | 3/3, 73 |
| `8FLQ_P-mut1-notpl` | 3/3, 344 | 3/3, 63 | 3/3, 59 |
| `8FLQ_P-mut3-notpl` | 3/3, 108 | 3/3, 57 | 3/3, 55 |
| `8FLQ_P-mut5-notpl` | 3/3, 1291 | 3/3, 83 | 3/3, 77 |

