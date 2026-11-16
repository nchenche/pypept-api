# Embedding benchmark — after-pr6-stereo-check

- Date: 2026-11-16T08:18:48+00:00; commit `1cb2d73`; RDKit 2025.09.1; Python 3.10.12
- Seeds: [1, 2, 3]; parallel runs: 16; wall limit per run: 1800.0 s; host: 32 CPUs
- Embed params sent: `null`
- Time = service call wall time; timed-out runs count as the wall limit (lower bound).

| Case | Runs | Outcomes | Median time (s) | Median embed calls | Backbone RMSD (Å) | Kept heavy RMSD (Å) | Clashes | Stereo mismatches | Top failure causes |
|---|---|---|---|---|---|---|---|---|---|
| `L30-native-tpltrans` | 3 | success 3 | 85.683 | 1 | 0.0 | 2.075 | 0 | 0 | EXCEEDED_TIMEOUT 3, MINIMIZE_FOURTH_DIMENSION 1, ETK_MINIMIZATION 1 |
| `L30-native-tplcis` | 3 | failed 1, success 2 | 155.502 | 2 | 0.0 | 2.381 | 0.5 | 0.0 | EXCEEDED_TIMEOUT 3, ETK_MINIMIZATION 1, MINIMIZE_FOURTH_DIMENSION 1 |
| `L30-mut1-tpltrans` | 3 | success 3 | 69.536 | 1 | 0.0 | 1.744 | 0 | 0 | – |
| `L30-mut3-tpltrans` | 3 | success 3 | 147.537 | 2 | 0.0 | 1.674 | 0 | 0 | – |
| `L30-mut3-tplcis` | 3 | success 3 | 52.352 | 1 | 0.0 | 2.19 | 4 | 0 | EXCEEDED_TIMEOUT 6, MINIMIZE_FOURTH_DIMENSION 3, ETK_MINIMIZATION 2 |
| `L30-mut5-tpltrans` | 3 | success 3 | 79.655 | 1 | 0.0 | 2.156 | 4 | 0 | – |
| `L40-native-tpltrans` | 3 | failed 2, success 1 | 1458.289 | 10 | 0.855 | 2.917 | 12 | 0 | EXCEEDED_TIMEOUT 51, MINIMIZE_FOURTH_DIMENSION 24, FIRST_MINIMIZATION 9 |
| `L40-native-tplcis` | 3 | failed 2, success 1 | 1498.777 | 10 | 0.646 | 2.896 | 4 | 0 | EXCEEDED_TIMEOUT 51, MINIMIZE_FOURTH_DIMENSION 22, FIRST_MINIMIZATION 9 |
| `L40-mut1-tpltrans` | 3 | failed 2, success 1 | 1328.822 | 10 | 0.274 | 2.446 | 11 | 0 | EXCEEDED_TIMEOUT 23, MINIMIZE_FOURTH_DIMENSION 6, FIRST_MINIMIZATION 4 |
| `L40-mut3-tpltrans` | 3 | success 3 | 423.017 | 3 | 0.0 | 2.15 | 0 | 0 | EXCEEDED_TIMEOUT 18, MINIMIZE_FOURTH_DIMENSION 7, ETK_MINIMIZATION 5 |
| `L40-mut3-tplcis` | 3 | failed 1, success 2 | 835.907 | 6 | 0.114 | 2.686 | 8.0 | 0.0 | FIRST_MINIMIZATION 22, EXCEEDED_TIMEOUT 20, MINIMIZE_FOURTH_DIMENSION 9 |
| `L40-mut5-tpltrans` | 3 | failed 2, success 1 | 1175.953 | 10 | 0.932 | 2.54 | 0 | 0 | EXCEEDED_TIMEOUT 14, MINIMIZE_FOURTH_DIMENSION 6, FIRST_MINIMIZATION 1 |
| `8FLQ_P-native-tpl` | 3 | success 3 | 100.764 | 1 | 0.0 | 2.128 | 0 | 0 | – |
| `8FLQ_P-mut1-tpl` | 3 | success 3 | 79.416 | 1 | 0.0 | 2.202 | 0 | 0 | FIRST_MINIMIZATION 1 |
| `8FLQ_P-mut3-tpl` | 3 | success 3 | 106.019 | 1 | 0.0 | 2.105 | 1 | 0 | – |
| `8FLQ_P-mut5-tpl` | 3 | success 3 | 98.198 | 1 | 0.0 | 2.092 | 1 | 0 | – |
