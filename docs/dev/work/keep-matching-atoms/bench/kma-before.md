# Embedding benchmark — kma-before

- Date: 2026-12-02T12:34:38+00:00; commit `5975394`; RDKit 2025.09.1; Python 3.10.12
- Seeds: [1, 2]; parallel runs: 8; wall limit per run: 1800 s; host: 32 CPUs
- Embed params sent: `null`
- Scenario `A-default`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild"}}`
- Time = service call wall time; timed-out runs count as the wall limit (lower bound).

| Case | Runs | Outcomes | Median time (s) | Max time (s) | Median embed calls | Backbone RMSD (Å) | Kept heavy RMSD (Å) | Clashes | Stereo mismatches | Pipeline | Validation | Peak RSS (MB) | Top failure causes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `L10-native-tpltrans [A-default]` | 2 | success 2 | 0.766 | 0.768 | 0.0 | 0.17 | 0.16 | 0.0 | 0.0 | A 2 | 2/2 | 221.45 | – |
| `L10-native-tplcis [A-default]` | 2 | success 2 | 1.083 | 1.129 | 0.0 | 0.207 | 0.204 | 0.0 | 0.0 | A 2 | 2/2 | 221.5 | – |
| `L10-mut1-tpltrans [A-default]` | 2 | success 2 | 6.576 | 6.644 | 1.0 | 0.174 | 0.164 | 0.0 | 0.0 | A 2 | 2/2 | 229.1 | – |
| `L10-mut3-tpltrans [A-default]` | 2 | success 2 | 26.324 | 27.599 | 1.0 | 0.279 | 0.208 | 0.0 | 0.0 | A 2 | 2/2 | 231.05 | ETK_MINIMIZATION 2 |
| `L10-mut3-tplcis [A-default]` | 2 | success 2 | 26.758 | 28.917 | 1.0 | 0.28 | 0.222 | 0.0 | 0.0 | A 2 | 2/2 | 230.15 | – |
| `L10-mut5-tpltrans [A-default]` | 2 | success 2 | 33.528 | 33.987 | 1.0 | 0.269 | 0.215 | 0.0 | 0.0 | A 2 | 2/2 | 230.7 | – |
| `L20-native-tpltrans [A-default]` | 2 | success 2 | 3.447 | 3.474 | 0.0 | 0.195 | 0.201 | 0.0 | 0.0 | A 2 | 2/2 | 230.95 | – |
| `L20-native-tplcis [A-default]` | 2 | success 2 | 3.732 | 3.94 | 0.0 | 0.174 | 0.186 | 0.0 | 0.0 | A 2 | 2/2 | 229.75 | – |
| `L20-mut1-tpltrans [A-default]` | 2 | success 2 | 9.973 | 10.331 | 1.0 | 0.207 | 0.21 | 0.0 | 0.0 | A 2 | 2/2 | 236.85 | – |
| `L20-mut3-tpltrans [A-default]` | 2 | success 2 | 44.386 | 44.613 | 2.0 | 0.378 | 0.209 | 0.0 | 0.0 | A 2 | 2/2 | 237.45 | FIRST_MINIMIZATION 5 |
| `L20-mut3-tplcis [A-default]` | 2 | success 2 | 44.755 | 45.207 | 2.0 | 0.242 | 0.217 | 0.0 | 0.0 | A 2 | 2/2 | 237.7 | – |
| `L20-mut5-tpltrans [A-default]` | 2 | success 2 | 84.14 | 84.841 | 3.0 | 0.322 | 0.22 | 0.0 | 0.0 | A 2 | 2/2 | 238.95 | EXCEEDED_TIMEOUT 4, MINIMIZE_FOURTH_DIMENSION 2, FIRST_MINIMIZATION 1 |
| `L30-native-tpltrans [A-default]` | 2 | success 2 | 9.622 | 10.398 | 0.0 | 0.177 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 245.45 | – |
| `L30-native-tplcis [A-default]` | 2 | success 2 | 9.968 | 10.266 | 0.0 | 0.226 | 0.232 | 0.0 | 0.0 | A 2 | 2/2 | 245.1 | – |
| `L30-mut1-tpltrans [A-default]` | 2 | success 2 | 14.473 | 14.512 | 1.0 | 0.176 | 0.199 | 0.0 | 0.0 | A 2 | 2/2 | 252.25 | – |
| `L30-mut3-tpltrans [A-default]` | 2 | success 2 | 74.102 | 75.434 | 3.0 | 0.234 | 0.21 | 0.0 | 0.0 | A 2 | 2/2 | 252.65 | EXCEEDED_TIMEOUT 4, MINIMIZE_FOURTH_DIMENSION 2, ETK_MINIMIZATION 1 |
| `L30-mut3-tplcis [A-default]` | 2 | success 2 | 82.02 | 82.956 | 3.0 | 0.282 | 0.238 | 0.0 | 0.0 | A 2 | 2/2 | 251.85 | ETK_MINIMIZATION 4, EXCEEDED_TIMEOUT 4, MINIMIZE_FOURTH_DIMENSION 2 |
| `L30-mut5-tpltrans [A-default]` | 2 | success 2 | 97.707 | 102.166 | 3.0 | 0.244 | 0.211 | 0.0 | 0.0 | A 2 | 2/2 | 253.4 | EXCEEDED_TIMEOUT 3, MINIMIZE_FOURTH_DIMENSION 1 |
| `L40-native-tpltrans [A-default]` | 2 | success 2 | 21.684 | 22.36 | 0.0 | 0.185 | 0.201 | 0.0 | 0.0 | A 2 | 2/2 | 263.9 | – |
| `L40-native-tplcis [A-default]` | 2 | success 2 | 15.66 | 15.959 | 0.0 | 0.186 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 265.35 | – |
| `L40-mut1-tpltrans [A-default]` | 2 | success 2 | 22.713 | 23.437 | 1.0 | 0.185 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 271.45 | – |
| `L40-mut3-tpltrans [A-default]` | 2 | success 2 | 72.108 | 73.927 | 3.0 | 0.211 | 0.194 | 0.0 | 0.0 | A 2 | 2/2 | 271.85 | EXCEEDED_TIMEOUT 3, ETK_MINIMIZATION 2, MINIMIZE_FOURTH_DIMENSION 1 |
| `L40-mut3-tplcis [A-default]` | 2 | success 2 | 51.694 | 53.867 | 2.0 | 0.211 | 0.206 | 0.0 | 0.0 | A 2 | 2/2 | 271.25 | – |
| `L40-mut5-tpltrans [A-default]` | 2 | success 2 | 90.272 | 90.295 | 3.0 | 0.215 | 0.198 | 0.0 | 0.0 | A 2 | 2/2 | 273.75 | EXCEEDED_TIMEOUT 4, MINIMIZE_FOURTH_DIMENSION 2, ETK_MINIMIZATION 1 |
| `8FLQ_P-native-tpl [A-default]` | 2 | success 2 | 26.985 | 28.852 | 1.0 | 0.19 | 0.288 | 0.0 | 0.0 | A 2 | 2/2 | 264.1 | – |
| `8FLQ_P-mut1-tpl [A-default]` | 2 | success 2 | 34.508 | 34.816 | 2.0 | 0.186 | 0.288 | 0.0 | 0.0 | A 2 | 2/2 | 264.25 | – |
| `8FLQ_P-mut3-tpl [A-default]` | 2 | success 2 | 36.888 | 38.82 | 3.0 | 0.227 | 0.299 | 0.0 | 0.0 | A 2 | 2/2 | 263.45 | ETK_MINIMIZATION 4, FIRST_MINIMIZATION 3 |
| `8FLQ_P-mut5-tpl [A-default]` | 2 | success 2 | 43.686 | 46.129 | 3.0 | 0.226 | 0.302 | 0.0 | 0.0 | A 2 | 2/2 | 266.85 | ETK_MINIMIZATION 4, FIRST_MINIMIZATION 3 |
