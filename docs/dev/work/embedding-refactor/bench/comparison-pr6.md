# Embedding benchmark comparison

## Summary (moved from status.md)

Successes are counted over 3 seeds per case, on the same
machine and parallel load as the baseline.

| Case group | Baseline | After PR 6 |
|---|---|---|
| 40-mers, no template (size-aware timeout, Q16) | 0/12 | **12/12**, median 314–465 s |
| 8FLQ chain P, template (centring + mode B) | 0/12 | **12/12**, median 79–106 s |
| 8FLQ chain P, no template | 12/12, median 108–1291 s | 12/12, median 57–83 s |
| 30-mers, no template | 12/12 | 12/12, mixed timing |
| Synthetic 30-mer templates | 18/18 | 17/18 |
| Synthetic 40-mer templates (20-residue disulfide loop) | 1/18 | 9/18 |

Every successful template result has 0 stereo mismatches. The remaining failures are the synthetic 40-mer
templates:

- **Native templates:** no attempt finishes within the ~134 s per-call timeout.
- **Edited templates:** every embedded structure has a wrong stereocentre and is rejected.

Mode A (PRs 7–9) targets these cases.

Baseline highlights: [`bench/baseline-2026-11-13.md`](baseline-2026-11-13.md). Two of them matter
for mode A:

- Unchanged residues end up with side chains 0.9–2.7 Å from the template, because only the backbone is
  restrained.
- Building a self-template for a 40-mer takes up to 22 min. These templates are cached.


- `baseline`: baseline-2026-11-13.json (commit `6704d87`, embed params `{"use_random_coords": true, "timeout": 50}`)
- `after-pr6`: after-pr6-2026-11-13.json (commit `2982ae0+dirty(app)`, embed params `null`)
- `after-pr6-stereo-check`: after-pr6-stereo-check-2026-11-16.json (commit `1cb2d73`, embed params `null`)

> `after-pr6` ran the PR 6 code (`2cea8ac`, mode B with `enforce_chirality=true`); its metadata reads
> `2982ae0+dirty(app)` because the run started while that commit was being written.
> `after-pr6-stereo-check` adds `1cb2d73` (stereo checked after embedding, enforcement off) and only reruns the
> template cases. All runs: 3 seeds, 16 runs in parallel on 32 cores, 1800 s limit.

Cells: successes/runs, median time (s; timed-out runs count as the wall limit).

| Case | baseline | after-pr6 | after-pr6-stereo-check |
|---|---|---|---|
| `L30-native-tpltrans` | 3/3, 85 | 1/3, 1120 | 3/3, 86 |
| `L30-native-tplcis` | 3/3, 47 | 0/3, 1149 | 2/3, 156 |
| `L30-mut1-tpltrans` | 3/3, 40 | 3/3, 65 | 3/3, 70 |
| `L30-mut3-tpltrans` | 3/3, 103 | 3/3, 192 | 3/3, 148 |
| `L30-mut3-tplcis` | 3/3, 308 | 1/3, 1102 | 3/3, 52 |
| `L30-mut5-tpltrans` | 3/3, 47 | 3/3, 188 | 3/3, 80 |
| `L40-native-tpltrans` | 0/3, 1800 | 1/3, 1542 | 1/3, 1458 |
| `L40-native-tplcis` | 0/3, 1800 | 0/3, 1574 | 1/3, 1499 |
| `L40-mut1-tpltrans` | 1/3, 1800 | 0/3, 1512 | 1/3, 1329 |
| `L40-mut3-tpltrans` | 0/3, 1800 | 0/3, 1597 | 3/3, 423 |
| `L40-mut3-tplcis` | 0/3, 1800 | 0/3, 1557 | 2/3, 836 |
| `L40-mut5-tpltrans` | 0/3, 1800 | 0/3, 1517 | 1/3, 1176 |
| `8FLQ_P-native-tpl` | 0/3, 1800 | 3/3, 309 | 3/3, 101 |
| `8FLQ_P-mut1-tpl` | 0/3, 1800 | 3/3, 676 | 3/3, 79 |
| `8FLQ_P-mut3-tpl` | 0/3, 1800 | 3/3, 372 | 3/3, 106 |
| `8FLQ_P-mut5-tpl` | 0/3, 1800 | 3/3, 70 | 3/3, 98 |
