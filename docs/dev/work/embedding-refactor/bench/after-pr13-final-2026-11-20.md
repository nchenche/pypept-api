# Embedding benchmark — after-pr13-final

- Date: 2026-11-20T09:20:54+00:00; commit `c8f3481`; RDKit 2025.09.1; Python 3.10.12
- Seeds: [1, 2, 3]; parallel runs: 16; wall limit per run: 1800 s; host: 32 CPUs
- Embed params sent: `null`
- Scenario `A-default`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild"}}`
- Time = service call wall time; timed-out runs count as the wall limit (lower bound).

| Case | Runs | Outcomes | Median time (s) | Max time (s) | Median embed calls | Backbone RMSD (Å) | Kept heavy RMSD (Å) | Clashes | Stereo mismatches | Pipeline | Validation | Peak RSS (MB) | Top failure causes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `L10-native-tpltrans [A-default]` | 3 | success 3 | 0.842 | 1.075 | 0 | 0.17 | 0.16 | 0 | 0 | A 3 | 3/3 | 291.1 | – |
| `L10-native-tplcis [A-default]` | 3 | success 3 | 1.114 | 1.16 | 0 | 0.207 | 0.204 | 0 | 0 | A 3 | 3/3 | 291.1 | – |
| `L10-mut1-tpltrans [A-default]` | 3 | success 3 | 6.733 | 7.024 | 1 | 0.176 | 0.168 | 0 | 0 | A 3 | 3/3 | 297.8 | – |
| `L10-mut3-tpltrans [A-default]` | 3 | success 3 | 26.918 | 27.695 | 1 | 0.292 | 0.216 | 0 | 0 | A 3 | 3/3 | 300.5 | ETK_MINIMIZATION 3 |
| `L10-mut3-tplcis [A-default]` | 3 | success 3 | 27.744 | 27.865 | 1 | 0.283 | 0.227 | 0 | 0 | A 3 | 3/3 | 299.0 | ETK_MINIMIZATION 1 |
| `L10-mut5-tpltrans [A-default]` | 3 | success 3 | 31.509 | 31.782 | 1 | 0.26 | 0.207 | 0 | 0 | A 3 | 3/3 | 300.6 | – |
| `L20-native-tpltrans [A-default]` | 3 | success 3 | 3.673 | 3.679 | 0 | 0.195 | 0.201 | 0 | 0 | A 3 | 3/3 | 295.3 | – |
| `L20-native-tplcis [A-default]` | 3 | success 3 | 3.308 | 3.462 | 0 | 0.174 | 0.186 | 0 | 0 | A 3 | 3/3 | 295.0 | – |
| `L20-mut1-tpltrans [A-default]` | 3 | success 3 | 9.862 | 10.253 | 1 | 0.193 | 0.202 | 0 | 0 | A 3 | 3/3 | 301.9 | – |
| `L20-mut3-tpltrans [A-default]` | 3 | success 3 | 44.13 | 44.804 | 2 | 0.369 | 0.211 | 0 | 0 | A 3 | 3/3 | 301.7 | FIRST_MINIMIZATION 8, LINEAR_DOUBLE_BOND 1 |
| `L20-mut3-tplcis [A-default]` | 3 | success 3 | 43.287 | 50.014 | 2 | 0.242 | 0.218 | 0 | 0 | A 3 | 3/3 | 301.4 | – |
| `L20-mut5-tpltrans [A-default]` | 3 | success 3 | 81.889 | 82.153 | 3 | 0.395 | 0.223 | 0 | 0 | A 3 | 3/3 | 302.7 | EXCEEDED_TIMEOUT 5, FIRST_MINIMIZATION 3, MINIMIZE_FOURTH_DIMENSION 2 |
| `L30-native-tpltrans [A-default]` | 3 | success 3 | 8.476 | 8.738 | 0 | 0.177 | 0.202 | 0 | 0 | A 3 | 3/3 | 310.4 | – |
| `L30-native-tplcis [A-default]` | 3 | success 3 | 10.006 | 10.021 | 0 | 0.226 | 0.232 | 0 | 0 | A 3 | 3/3 | 309.8 | – |
| `L30-mut1-tpltrans [A-default]` | 3 | success 3 | 13.91 | 14.819 | 1 | 0.176 | 0.199 | 0 | 0 | A 3 | 3/3 | 317.0 | – |
| `L30-mut3-tpltrans [A-default]` | 3 | success 3 | 71.639 | 75.438 | 3 | 0.235 | 0.211 | 0 | 0 | A 3 | 3/3 | 316.2 | EXCEEDED_TIMEOUT 6, MINIMIZE_FOURTH_DIMENSION 3 |
| `L30-mut3-tplcis [A-default]` | 3 | success 3 | 79.267 | 81.124 | 3 | 0.278 | 0.234 | 0 | 0 | A 3 | 3/3 | 315.9 | EXCEEDED_TIMEOUT 5, ETK_MINIMIZATION 4, MINIMIZE_FOURTH_DIMENSION 2 |
| `L30-mut5-tpltrans [A-default]` | 3 | success 3 | 94.102 | 98.049 | 3 | 0.245 | 0.212 | 0 | 0 | A 3 | 3/3 | 318.1 | EXCEEDED_TIMEOUT 6, MINIMIZE_FOURTH_DIMENSION 3 |
| `L40-native-tpltrans [A-default]` | 3 | success 3 | 18.766 | 20.077 | 0 | 0.185 | 0.201 | 0 | 0 | A 3 | 3/3 | 328.6 | – |
| `L40-native-tplcis [A-default]` | 3 | success 3 | 16.228 | 16.585 | 0 | 0.186 | 0.202 | 0 | 0 | A 3 | 3/3 | 328.9 | – |
| `L40-mut1-tpltrans [A-default]` | 3 | success 3 | 23.648 | 24.358 | 1 | 0.185 | 0.202 | 0 | 0 | A 3 | 3/3 | 336.5 | ETK_MINIMIZATION 1 |
| `L40-mut3-tpltrans [A-default]` | 3 | success 3 | 68.715 | 69.351 | 3 | 0.207 | 0.195 | 0 | 0 | A 3 | 3/3 | 336.1 | EXCEEDED_TIMEOUT 4, MINIMIZE_FOURTH_DIMENSION 2, ETK_MINIMIZATION 1 |
| `L40-mut3-tplcis [A-default]` | 3 | success 3 | 53.058 | 56.556 | 2 | 0.211 | 0.207 | 0 | 0 | A 3 | 3/3 | 335.5 | ETK_MINIMIZATION 1 |
| `L40-mut5-tpltrans [A-default]` | 3 | success 3 | 87.241 | 87.496 | 3 | 0.215 | 0.197 | 0 | 0 | A 3 | 3/3 | 337.5 | EXCEEDED_TIMEOUT 4, MINIMIZE_FOURTH_DIMENSION 2, ETK_MINIMIZATION 1 |
| `8FLQ_P-native-tpl [A-default]` | 3 | success 3 | 28.164 | 28.358 | 1 | 0.189 | 0.288 | 0 | 0 | A 3 | 3/3 | 328.0 | – |
| `8FLQ_P-mut1-tpl [A-default]` | 3 | success 3 | 32.767 | 39.574 | 2 | 0.187 | 0.288 | 0 | 0 | A 3 | 3/3 | 328.8 | – |
| `8FLQ_P-mut3-tpl [A-default]` | 3 | success 3 | 34.628 | 36.329 | 3 | 0.212 | 0.298 | 0 | 0 | A 3 | 3/3 | 328.6 | FIRST_MINIMIZATION 5, ETK_MINIMIZATION 5 |
| `8FLQ_P-mut5-tpl [A-default]` | 3 | success 3 | 43.427 | 46.661 | 3 | 0.206 | 0.302 | 0 | 0 | A 3 | 3/3 | 330.3 | FIRST_MINIMIZATION 5, ETK_MINIMIZATION 5 |
