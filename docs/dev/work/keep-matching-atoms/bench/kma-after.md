# Embedding benchmark — kma-after

- Date: 2026-12-02T12:34:39+00:00; commit `4232f43`; RDKit 2025.09.1; Python 3.10.12
- Seeds: [1, 2]; parallel runs: 8; wall limit per run: 1800 s; host: 32 CPUs
- Embed params sent: `null`
- Scenario `A-default`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild"}}`
- Time = service call wall time; timed-out runs count as the wall limit (lower bound).

| Case | Runs | Outcomes | Median time (s) | Max time (s) | Median embed calls | Backbone RMSD (Å) | Kept heavy RMSD (Å) | Clashes | Stereo mismatches | Pipeline | Validation | Peak RSS (MB) | Top failure causes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `L10-native-tpltrans [A-default]` | 2 | success 2 | 0.756 | 0.762 | 0.0 | 0.17 | 0.16 | 0.0 | 0.0 | A 2 | 2/2 | 221.85 | – |
| `L10-native-tplcis [A-default]` | 2 | success 2 | 1.018 | 1.067 | 0.0 | 0.207 | 0.204 | 0.0 | 0.0 | A 2 | 2/2 | 221.9 | – |
| `L10-mut1-tpltrans [A-default]` | 2 | success 2 | 6.552 | 6.573 | 1.0 | 0.174 | 0.164 | 0.0 | 0.0 | A 2 | 2/2 | 228.75 | – |
| `L10-mut3-tpltrans [A-default]` | 2 | success 2 | 26.761 | 27.837 | 1.0 | 0.279 | 0.208 | 0.0 | 0.0 | A 2 | 2/2 | 230.25 | ETK_MINIMIZATION 2 |
| `L10-mut3-tplcis [A-default]` | 2 | success 2 | 26.639 | 28.445 | 1.0 | 0.28 | 0.222 | 0.0 | 0.0 | A 2 | 2/2 | 230.25 | – |
| `L10-mut5-tpltrans [A-default]` | 2 | success 2 | 28.4 | 29.388 | 1.0 | 0.256 | 0.204 | 0.0 | 0.0 | A 2 | 2/2 | 231.7 | – |
| `L20-native-tpltrans [A-default]` | 2 | success 2 | 3.573 | 3.812 | 0.0 | 0.195 | 0.201 | 0.0 | 0.0 | A 2 | 2/2 | 230.7 | – |
| `L20-native-tplcis [A-default]` | 2 | success 2 | 3.632 | 3.66 | 0.0 | 0.174 | 0.186 | 0.0 | 0.0 | A 2 | 2/2 | 230.85 | – |
| `L20-mut1-tpltrans [A-default]` | 2 | success 2 | 9.587 | 9.783 | 1.0 | 0.207 | 0.21 | 0.0 | 0.0 | A 2 | 2/2 | 237.8 | – |
| `L20-mut3-tpltrans [A-default]` | 2 | success 2 | 44.647 | 45.321 | 2.0 | 0.378 | 0.209 | 0.0 | 0.0 | A 2 | 2/2 | 237.4 | FIRST_MINIMIZATION 5 |
| `L20-mut3-tplcis [A-default]` | 2 | success 2 | 44.121 | 44.25 | 2.0 | 0.242 | 0.217 | 0.0 | 0.0 | A 2 | 2/2 | 237.9 | – |
| `L20-mut5-tpltrans [A-default]` | 2 | success 2 | 76.715 | 77.716 | 3.0 | 0.255 | 0.226 | 0.0 | 0.0 | A 2 | 2/2 | 238.95 | EXCEEDED_TIMEOUT 2, ETK_MINIMIZATION 1, FIRST_MINIMIZATION 1 |
| `L30-native-tpltrans [A-default]` | 2 | success 2 | 8.885 | 9.123 | 0.0 | 0.177 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 246.3 | – |
| `L30-native-tplcis [A-default]` | 2 | success 2 | 10.174 | 10.307 | 0.0 | 0.226 | 0.232 | 0.0 | 0.0 | A 2 | 2/2 | 245.9 | – |
| `L30-mut1-tpltrans [A-default]` | 2 | success 2 | 14.031 | 14.18 | 1.0 | 0.176 | 0.199 | 0.0 | 0.0 | A 2 | 2/2 | 252.55 | – |
| `L30-mut3-tpltrans [A-default]` | 2 | success 2 | 73.657 | 73.69 | 3.0 | 0.234 | 0.21 | 0.0 | 0.0 | A 2 | 2/2 | 252.5 | EXCEEDED_TIMEOUT 4, MINIMIZE_FOURTH_DIMENSION 2 |
| `L30-mut3-tplcis [A-default]` | 2 | success 2 | 82.146 | 84.854 | 3.0 | 0.282 | 0.238 | 0.0 | 0.0 | A 2 | 2/2 | 251.95 | ETK_MINIMIZATION 4, EXCEEDED_TIMEOUT 4, MINIMIZE_FOURTH_DIMENSION 2 |
| `L30-mut5-tpltrans [A-default]` | 2 | success 2 | 100.408 | 100.784 | 3.0 | 0.246 | 0.213 | 0.0 | 0.0 | A 2 | 2/2 | 254.2 | EXCEEDED_TIMEOUT 3, MINIMIZE_FOURTH_DIMENSION 1 |
| `L40-native-tpltrans [A-default]` | 2 | success 2 | 19.622 | 19.791 | 0.0 | 0.185 | 0.201 | 0.0 | 0.0 | A 2 | 2/2 | 265.35 | – |
| `L40-native-tplcis [A-default]` | 2 | success 2 | 15.515 | 16.08 | 0.0 | 0.186 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 265.4 | – |
| `L40-mut1-tpltrans [A-default]` | 2 | success 2 | 23.555 | 24.389 | 1.0 | 0.185 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 272.45 | – |
| `L40-mut3-tpltrans [A-default]` | 2 | success 2 | 62.871 | 70.043 | 2.5 | 0.207 | 0.196 | 0.0 | 0.0 | A 2 | 2/2 | 272.25 | EXCEEDED_TIMEOUT 2, MINIMIZE_FOURTH_DIMENSION 1, ETK_MINIMIZATION 1 |
| `L40-mut3-tplcis [A-default]` | 2 | success 2 | 56.142 | 58.545 | 2.0 | 0.211 | 0.206 | 0.0 | 0.0 | A 2 | 2/2 | 271.3 | – |
| `L40-mut5-tpltrans [A-default]` | 2 | success 2 | 95.451 | 98.913 | 3.0 | 0.218 | 0.198 | 0.0 | 0.0 | A 2 | 2/2 | 273.3 | EXCEEDED_TIMEOUT 4, MINIMIZE_FOURTH_DIMENSION 2 |
| `8FLQ_P-native-tpl [A-default]` | 2 | success 2 | 28.415 | 32.169 | 1.0 | 0.19 | 0.288 | 0.0 | 0.0 | A 2 | 2/2 | 263.6 | – |
| `8FLQ_P-mut1-tpl [A-default]` | 2 | success 2 | 34.517 | 35.574 | 2.0 | 0.186 | 0.288 | 0.0 | 0.0 | A 2 | 2/2 | 264.1 | – |
| `8FLQ_P-mut3-tpl [A-default]` | 2 | success 2 | 36.752 | 38.386 | 3.0 | 0.227 | 0.299 | 0.0 | 0.0 | A 2 | 2/2 | 264.25 | ETK_MINIMIZATION 4, FIRST_MINIMIZATION 3 |
| `8FLQ_P-mut5-tpl [A-default]` | 2 | success 2 | 46.073 | 48.362 | 3.0 | 0.226 | 0.302 | 0.0 | 0.0 | A 2 | 2/2 | 266.0 | ETK_MINIMIZATION 4, FIRST_MINIMIZATION 3 |
