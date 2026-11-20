# Embedding benchmark — after-pr13-sweep

- Date: 2026-11-19T14:42:51+00:00; commit `6a5c106`; RDKit 2025.09.1; Python 3.10.12
- Seeds: [1, 2]; parallel runs: 16; wall limit per run: 1800 s; host: 32 CPUs
- Embed params sent: `null`
- Scenario `A-k1-backbone`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild", "flank_size": 1, "anchor_atom_set": "backbone"}}`
- Scenario `A-k1-backbone_cb`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild", "flank_size": 1, "anchor_atom_set": "backbone_cb"}}`
- Scenario `A-k1-flank_heavy`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild", "flank_size": 1, "anchor_atom_set": "flank_heavy"}}`
- Scenario `A-k2-backbone`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild", "flank_size": 2, "anchor_atom_set": "backbone"}}`
- Scenario `A-k2-backbone_cb`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild", "flank_size": 2, "anchor_atom_set": "backbone_cb"}}`
- Scenario `A-k2-flank_heavy`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild", "flank_size": 2, "anchor_atom_set": "flank_heavy"}}`
- Scenario `A-k3-backbone`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild", "flank_size": 3, "anchor_atom_set": "backbone"}}`
- Scenario `A-k3-backbone_cb`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild", "flank_size": 3, "anchor_atom_set": "backbone_cb"}}`
- Scenario `A-k3-flank_heavy`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild", "flank_size": 3, "anchor_atom_set": "flank_heavy"}}`
- Scenario `A-fast`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild"}, "preset": "fast"}`
- Scenario `A-thorough`: embedding_options `{"embedding": {"num_threads": 1}, "template": {"template_mode": "local_rebuild"}, "preset": "thorough"}`
- Scenario `B-bounds`: embedding_options `{"template": {"template_mode": "global_restrained", "restraint_mode": "bounds_tolerance"}}`
- Scenario `B-fast`: embedding_options `{"preset": "fast", "template": {"template_mode": "global_restrained"}}`
- Scenario `B-thorough`: embedding_options `{"preset": "thorough", "template": {"template_mode": "global_restrained"}}`
- Time = service call wall time; timed-out runs count as the wall limit (lower bound).

| Case | Runs | Outcomes | Median time (s) | Max time (s) | Median embed calls | Backbone RMSD (Å) | Kept heavy RMSD (Å) | Clashes | Stereo mismatches | Pipeline | Validation | Peak RSS (MB) | Top failure causes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `L30-mut3-tpltrans [A-k1-backbone]` | 2 | error 1, success 1 | 24.59 | 27.888 | 3.0 | 0.243 | 0.215 | 0 | 0 | A 1 | 1/1 | 308.75 | CHECK_CHIRAL_CENTERS2 4, ETK_MINIMIZATION 3, FINAL_CHIRAL_BOUNDS 3 |
| `L30-mut3-tpltrans [A-k1-backbone_cb]` | 2 | error 1, success 1 | 26.545 | 28.054 | 3.0 | 0.245 | 0.212 | 0 | 0 | A 1 | 1/1 | 309.5 | FINAL_CHIRAL_BOUNDS 3, ETK_MINIMIZATION 1, CHECK_CHIRAL_CENTERS2 1 |
| `L30-mut3-tpltrans [A-k1-flank_heavy]` | 2 | success 2 | 19.088 | 19.613 | 3.0 | 0.244 | 0.213 | 0.0 | 0.0 | A 2 | 2/2 | 316.4 | ETK_MINIMIZATION 12, FINAL_CHIRAL_BOUNDS 11 |
| `L30-mut3-tpltrans [A-k2-backbone]` | 2 | success 2 | 60.948 | 70.501 | 2.5 | 0.234 | 0.21 | 0.0 | 0.0 | A 2 | 2/2 | 316.45 | FINAL_CHIRAL_BOUNDS 2, EXCEEDED_TIMEOUT 1, CHECK_CHIRAL_CENTERS2 1 |
| `L30-mut3-tpltrans [A-k2-backbone_cb]` | 2 | success 2 | 73.674 | 73.715 | 3.0 | 0.24 | 0.212 | 0.0 | 0.0 | A 2 | 2/2 | 315.9 | FINAL_CHIRAL_BOUNDS 4, EXCEEDED_TIMEOUT 3, CHECK_CHIRAL_CENTERS2 2 |
| `L30-mut3-tpltrans [A-k2-flank_heavy]` | 2 | error 1, success 1 | 97.767 | 103.612 | 4.0 | 0.25 | 0.212 | 0 | 0 | A 1 | 1/1 | 310.8 | FINAL_CHIRAL_BOUNDS 45, EXCEEDED_TIMEOUT 7, MINIMIZE_FOURTH_DIMENSION 3 |
| `L30-mut3-tpltrans [A-k3-backbone]` | 2 | success 2 | 120.373 | 134.461 | 3.5 | 0.247 | 0.213 | 0.0 | 0.0 | A 2 | 2/2 | 317.2 | FINAL_CHIRAL_BOUNDS 8, EXCEEDED_TIMEOUT 5, MINIMIZE_FOURTH_DIMENSION 2 |
| `L30-mut3-tpltrans [A-k3-backbone_cb]` | 2 | success 2 | 112.924 | 126.847 | 3.5 | 0.249 | 0.216 | 0.0 | 0.0 | A 2 | 2/2 | 316.75 | EXCEEDED_TIMEOUT 5, FINAL_CHIRAL_BOUNDS 2, MINIMIZE_FOURTH_DIMENSION 2 |
| `L30-mut3-tpltrans [A-k3-flank_heavy]` | 2 | error 1, success 1 | 130.3 | 138.471 | 4.0 | 0.237 | 0.212 | 0 | 0 | A 1 | 1/1 | 312.8 | FINAL_CHIRAL_BOUNDS 29, EXCEEDED_TIMEOUT 5, MINIMIZE_FOURTH_DIMENSION 1 |
| `L30-mut3-tpltrans [A-fast]` | 2 | error 2 | 20.41 | 21.878 | 3.0 | – | – | – | – | – | – | 301.45 | ETK_MINIMIZATION 1, FINAL_CHIRAL_BOUNDS 1, CHECK_CHIRAL_CENTERS2 1 |
| `L30-mut3-tpltrans [A-thorough]` | 2 | success 2 | 193.283 | 199.874 | 5.0 | 0.236 | 0.212 | 0.0 | 0.0 | A 2 | 2/2 | 316.75 | FINAL_CHIRAL_BOUNDS 14, EXCEEDED_TIMEOUT 11, MINIMIZE_FOURTH_DIMENSION 5 |
| `L30-mut3-tpltrans [B-bounds]` | 2 | success 2 | 175.649 | 226.826 | 3.0 | 6.025 | 7.607 | 2.0 | 0.0 | B 2 | – | 341.05 | FIRST_MINIMIZATION 4, LINEAR_DOUBLE_BOND 1 |
| `L30-mut3-tpltrans [B-fast]` | 2 | success 2 | 132.849 | 172.835 | 3.0 | 0.065 | 1.689 | 0.0 | 0.0 | B 2 | – | 341.25 | EXCEEDED_TIMEOUT 1 |
| `L30-mut3-tpltrans [B-thorough]` | 2 | success 2 | 91.559 | 91.677 | 2.0 | 0.0 | 1.824 | 0.0 | 0.0 | B 2 | – | 341.8 | – |
| `L40-mut1-tpltrans [A-k1-backbone]` | 2 | success 2 | 19.865 | 20.001 | 1.0 | 0.185 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 336.1 | – |
| `L40-mut1-tpltrans [A-k1-backbone_cb]` | 2 | success 2 | 20.214 | 20.3 | 1.0 | 0.184 | 0.201 | 0.0 | 0.0 | A 2 | 2/2 | 336.5 | – |
| `L40-mut1-tpltrans [A-k1-flank_heavy]` | 2 | success 2 | 19.8 | 19.832 | 1.0 | 0.184 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 336.15 | FIRST_MINIMIZATION 16 |
| `L40-mut1-tpltrans [A-k2-backbone]` | 2 | success 2 | 21.42 | 21.849 | 1.0 | 0.185 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 336.8 | – |
| `L40-mut1-tpltrans [A-k2-backbone_cb]` | 2 | success 2 | 21.028 | 21.728 | 1.0 | 0.185 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 336.85 | – |
| `L40-mut1-tpltrans [A-k2-flank_heavy]` | 2 | success 2 | 22.155 | 22.633 | 1.0 | 0.185 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 336.0 | FINAL_CHIRAL_BOUNDS 4, ETK_MINIMIZATION 2, FIRST_MINIMIZATION 1 |
| `L40-mut1-tpltrans [A-k3-backbone]` | 2 | success 2 | 37.797 | 38.042 | 1.0 | 0.185 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 336.0 | FINAL_CHIRAL_BOUNDS 24, CHECK_CHIRAL_CENTERS2 4, ETK_MINIMIZATION 1 |
| `L40-mut1-tpltrans [A-k3-backbone_cb]` | 2 | success 2 | 26.484 | 27.098 | 1.0 | 0.185 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 336.45 | – |
| `L40-mut1-tpltrans [A-k3-flank_heavy]` | 2 | success 2 | 23.936 | 23.987 | 1.0 | 0.185 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 336.85 | – |
| `L40-mut1-tpltrans [A-fast]` | 2 | success 2 | 18.345 | 18.625 | 1.0 | 0.185 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 336.45 | – |
| `L40-mut1-tpltrans [A-thorough]` | 2 | success 2 | 84.078 | 96.113 | 2.5 | 0.184 | 0.202 | 0.0 | 0.0 | A 2 | 2/2 | 336.7 | FINAL_CHIRAL_BOUNDS 70, CHECK_CHIRAL_CENTERS2 10, EXCEEDED_TIMEOUT 5 |
| `L40-mut1-tpltrans [B-bounds]` | 2 | failed 1, success 1 | 683.151 | 1100.198 | 6.0 | 0.192 | 2.102 | 7 | 0 | B 2 | – | 382.85 | FIRST_MINIMIZATION 12, EXCEEDED_TIMEOUT 5, MINIMIZE_FOURTH_DIMENSION 2 |
| `L40-mut1-tpltrans [B-fast]` | 2 | failed 2 | 748.673 | 755.698 | 10.0 | – | – | – | – | B 2 | – | 395.15 | EXCEEDED_TIMEOUT 31, MINIMIZE_FOURTH_DIMENSION 13, FIRST_MINIMIZATION 4 |
| `L40-mut1-tpltrans [B-thorough]` | 2 | success 2 | 295.488 | 477.262 | 3.0 | 0.037 | 2.241 | 2.0 | 0.0 | B 2 | – | 382.95 | FIRST_MINIMIZATION 3 |
| `L40-mut3-tpltrans [A-k1-backbone]` | 2 | success 2 | 26.707 | 27.134 | 3.0 | 0.206 | 0.195 | 0.0 | 0.0 | A 2 | 2/2 | 336.25 | FINAL_CHIRAL_BOUNDS 11, ETK_MINIMIZATION 5 |
| `L40-mut3-tpltrans [A-k1-backbone_cb]` | 2 | success 2 | 28.722 | 28.795 | 3.0 | 0.207 | 0.197 | 0.0 | 0.0 | A 2 | 2/2 | 335.25 | ETK_MINIMIZATION 15, FINAL_CHIRAL_BOUNDS 15 |
| `L40-mut3-tpltrans [A-k1-flank_heavy]` | 2 | success 2 | 23.209 | 23.855 | 3.0 | 0.206 | 0.196 | 0.0 | 0.0 | A 2 | 2/2 | 335.7 | ETK_MINIMIZATION 16, FINAL_CHIRAL_BOUNDS 13, CHECK_CHIRAL_CENTERS2 2 |
| `L40-mut3-tpltrans [A-k2-backbone]` | 2 | success 2 | 75.165 | 77.074 | 3.0 | 0.206 | 0.195 | 0.0 | 0.0 | A 2 | 2/2 | 335.15 | FINAL_CHIRAL_BOUNDS 8, ETK_MINIMIZATION 4, EXCEEDED_TIMEOUT 4 |
| `L40-mut3-tpltrans [A-k2-backbone_cb]` | 2 | success 2 | 64.475 | 74.51 | 2.5 | 0.205 | 0.195 | 0.0 | 0.0 | A 2 | 2/2 | 336.0 | ETK_MINIMIZATION 7, EXCEEDED_TIMEOUT 2, MINIMIZE_FOURTH_DIMENSION 1 |
| `L40-mut3-tpltrans [A-k2-flank_heavy]` | 2 | success 2 | 64.638 | 77.479 | 2.5 | 0.206 | 0.195 | 0.0 | 0.0 | A 2 | 2/2 | 335.85 | ETK_MINIMIZATION 16, FINAL_CHIRAL_BOUNDS 5, EXCEEDED_TIMEOUT 2 |
| `L40-mut3-tpltrans [A-k3-backbone]` | 2 | success 2 | 123.745 | 131.268 | 3.5 | 0.206 | 0.195 | 0.0 | 0.0 | A 2 | 2/2 | 336.7 | FINAL_CHIRAL_BOUNDS 6, EXCEEDED_TIMEOUT 4, MINIMIZE_FOURTH_DIMENSION 1 |
| `L40-mut3-tpltrans [A-k3-backbone_cb]` | 2 | success 2 | 121.003 | 130.233 | 3.5 | 0.21 | 0.197 | 0.0 | 0.0 | A 2 | 2/2 | 335.75 | EXCEEDED_TIMEOUT 5, ETK_MINIMIZATION 5, FINAL_CHIRAL_BOUNDS 4 |
| `L40-mut3-tpltrans [A-k3-flank_heavy]` | 2 | error 2 | 139.411 | 140.667 | 3.0 | – | – | – | – | – | – | 293.95 | FINAL_CHIRAL_BOUNDS 50, ETK_MINIMIZATION 33, CHECK_CHIRAL_CENTERS2 17 |
| `L40-mut3-tpltrans [A-fast]` | 2 | success 2 | 21.014 | 21.868 | 3.0 | 0.206 | 0.193 | 0.0 | 0.0 | A 2 | 2/2 | 335.15 | FINAL_CHIRAL_BOUNDS 5, ETK_MINIMIZATION 1 |
| `L40-mut3-tpltrans [A-thorough]` | 2 | success 2 | 191.471 | 193.503 | 5.0 | 0.205 | 0.194 | 0.0 | 0.0 | A 2 | 2/2 | 336.2 | EXCEEDED_TIMEOUT 10, FINAL_CHIRAL_BOUNDS 10, MINIMIZE_FOURTH_DIMENSION 4 |
| `L40-mut3-tpltrans [B-bounds]` | 2 | failed 1, success 1 | 1118.824 | 1230.97 | 9.5 | 7.205 | 8.75 | 4 | 0 | B 2 | – | 394.4 | FIRST_MINIMIZATION 22, EXCEEDED_TIMEOUT 13, MINIMIZE_FOURTH_DIMENSION 6 |
| `L40-mut3-tpltrans [B-fast]` | 2 | failed 2 | 766.592 | 798.514 | 10.0 | – | – | – | – | B 2 | – | 393.75 | EXCEEDED_TIMEOUT 34, MINIMIZE_FOURTH_DIMENSION 14, ETK_MINIMIZATION 3 |
| `L40-mut3-tpltrans [B-thorough]` | 2 | success 2 | 456.618 | 798.408 | 3.5 | 0.134 | 2.26 | 6.5 | 0.0 | B 2 | – | 382.25 | ETK_MINIMIZATION 3, FIRST_MINIMIZATION 2, LINEAR_DOUBLE_BOND 1 |
| `8FLQ_P-mut3-tpl [A-k1-backbone]` | 2 | error 1, success 1 | 43.508 | 44.357 | 3.0 | 0.336 | 0.296 | 0 | 0 | A 1 | 1/1 | 320.55 | FINAL_CHIRAL_BOUNDS 4, FIRST_MINIMIZATION 1 |
| `8FLQ_P-mut3-tpl [A-k1-backbone_cb]` | 2 | success 2 | 31.492 | 31.85 | 3.0 | 0.216 | 0.299 | 0.0 | 0.0 | A 2 | 2/2 | 328.6 | FINAL_CHIRAL_BOUNDS 7, FIRST_MINIMIZATION 3 |
| `8FLQ_P-mut3-tpl [A-k1-flank_heavy]` | 2 | success 2 | 37.877 | 39.09 | 3.0 | 0.336 | 0.298 | 0.0 | 0.0 | A 2 | 2/2 | 328.55 | FINAL_CHIRAL_BOUNDS 14, FIRST_MINIMIZATION 3 |
| `8FLQ_P-mut3-tpl [A-k2-backbone]` | 2 | success 2 | 38.834 | 39.698 | 3.0 | 0.248 | 0.3 | 0.0 | 0.0 | A 2 | 2/2 | 328.5 | FINAL_CHIRAL_BOUNDS 16, CHECK_CHIRAL_CENTERS2 7, FIRST_MINIMIZATION 7 |
| `8FLQ_P-mut3-tpl [A-k2-backbone_cb]` | 2 | success 2 | 38.939 | 43.501 | 3.0 | 0.247 | 0.301 | 0.0 | 0.0 | A 2 | 2/2 | 328.25 | FINAL_CHIRAL_BOUNDS 15, FIRST_MINIMIZATION 4, ETK_MINIMIZATION 3 |
| `8FLQ_P-mut3-tpl [A-k2-flank_heavy]` | 2 | success 2 | 36.251 | 37.689 | 3.0 | 0.25 | 0.302 | 0.0 | 0.0 | A 2 | 2/2 | 328.55 | FIRST_MINIMIZATION 32, FINAL_CHIRAL_BOUNDS 15, ETK_MINIMIZATION 7 |
| `8FLQ_P-mut3-tpl [A-k3-backbone]` | 2 | success 2 | 74.698 | 76.683 | 4.0 | 0.206 | 0.297 | 0.0 | 0.0 | A 2 | 2/2 | 328.3 | FINAL_CHIRAL_BOUNDS 47, CHECK_CHIRAL_CENTERS2 8, ETK_MINIMIZATION 8 |
| `8FLQ_P-mut3-tpl [A-k3-backbone_cb]` | 2 | success 2 | 48.706 | 50.26 | 3.0 | 0.202 | 0.295 | 0.0 | 0.0 | A 2 | 2/2 | 327.75 | FINAL_CHIRAL_BOUNDS 18, ETK_MINIMIZATION 5, FIRST_MINIMIZATION 3 |
| `8FLQ_P-mut3-tpl [A-k3-flank_heavy]` | 2 | success 2 | 54.035 | 56.914 | 3.0 | 0.216 | 0.301 | 0.0 | 0.0 | A 2 | 2/2 | 328.15 | FINAL_CHIRAL_BOUNDS 34, ETK_MINIMIZATION 3, CHECK_CHIRAL_CENTERS2 1 |
| `8FLQ_P-mut3-tpl [A-fast]` | 2 | success 2 | 19.361 | 19.812 | 3.0 | 0.249 | 0.302 | 0.0 | 0.0 | A 2 | 2/2 | 327.9 | FINAL_CHIRAL_BOUNDS 2, FIRST_MINIMIZATION 1 |
| `8FLQ_P-mut3-tpl [A-thorough]` | 2 | success 2 | 160.507 | 174.681 | 5.5 | 0.21 | 0.299 | 0.0 | 0.0 | A 2 | 2/2 | 328.45 | FINAL_CHIRAL_BOUNDS 103, ETK_MINIMIZATION 19, CHECK_CHIRAL_CENTERS2 14 |
| `8FLQ_P-mut3-tpl [B-bounds]` | 2 | success 2 | 125.349 | 173.848 | 1.5 | 2.697 | 5.351 | 9.5 | 0.0 | B 2 | – | 359.4 | FIRST_MINIMIZATION 13, LINEAR_DOUBLE_BOND 1, EXCEEDED_TIMEOUT 1 |
| `8FLQ_P-mut3-tpl [B-fast]` | 2 | success 2 | 56.88 | 60.163 | 1.0 | 0.0 | 2.043 | 1.0 | 0.0 | B 2 | – | 349.25 | – |
| `8FLQ_P-mut3-tpl [B-thorough]` | 2 | success 2 | 56.731 | 60.06 | 1.0 | 0.0 | 2.043 | 1.0 | 0.0 | B 2 | – | 349.3 | – |
| `8FLQ_P-mut5-tpl [A-k1-backbone]` | 2 | error 1, success 1 | 54.428 | 58.394 | 3.0 | 0.333 | 0.3 | 0 | 0 | A 1 | 1/1 | 322.65 | FINAL_CHIRAL_BOUNDS 4, FIRST_MINIMIZATION 1 |
| `8FLQ_P-mut5-tpl [A-k1-backbone_cb]` | 2 | success 2 | 37.716 | 38.999 | 3.0 | 0.21 | 0.303 | 0.0 | 0.0 | A 2 | 2/2 | 330.9 | FINAL_CHIRAL_BOUNDS 7, FIRST_MINIMIZATION 3 |
| `8FLQ_P-mut5-tpl [A-k1-flank_heavy]` | 2 | success 2 | 47.344 | 50.759 | 3.0 | 0.273 | 0.302 | 0.0 | 0.0 | A 2 | 2/2 | 330.65 | FINAL_CHIRAL_BOUNDS 12, FIRST_MINIMIZATION 3 |
| `8FLQ_P-mut5-tpl [A-k2-backbone]` | 2 | success 2 | 50.0 | 50.53 | 3.0 | 0.247 | 0.305 | 0.0 | 0.0 | A 2 | 2/2 | 330.3 | FINAL_CHIRAL_BOUNDS 16, FIRST_MINIMIZATION 7, CHECK_CHIRAL_CENTERS2 6 |
| `8FLQ_P-mut5-tpl [A-k2-backbone_cb]` | 2 | success 2 | 51.407 | 55.512 | 3.0 | 0.248 | 0.306 | 0.0 | 0.0 | A 2 | 2/2 | 330.9 | FINAL_CHIRAL_BOUNDS 18, FIRST_MINIMIZATION 4, ETK_MINIMIZATION 3 |
| `8FLQ_P-mut5-tpl [A-k2-flank_heavy]` | 2 | success 2 | 45.992 | 47.323 | 3.0 | 0.25 | 0.307 | 0.0 | 0.0 | A 2 | 2/2 | 330.6 | FIRST_MINIMIZATION 32, FINAL_CHIRAL_BOUNDS 15, ETK_MINIMIZATION 7 |
| `8FLQ_P-mut5-tpl [A-k3-backbone]` | 2 | success 2 | 87.697 | 88.084 | 4.0 | 0.204 | 0.302 | 0.0 | 0.0 | A 2 | 2/2 | 330.3 | FINAL_CHIRAL_BOUNDS 54, ETK_MINIMIZATION 8, CHECK_CHIRAL_CENTERS2 7 |
| `8FLQ_P-mut5-tpl [A-k3-backbone_cb]` | 2 | success 2 | 59.703 | 61.08 | 3.0 | 0.197 | 0.299 | 0.0 | 0.0 | A 2 | 2/2 | 331.0 | FINAL_CHIRAL_BOUNDS 19, ETK_MINIMIZATION 5, FIRST_MINIMIZATION 3 |
| `8FLQ_P-mut5-tpl [A-k3-flank_heavy]` | 2 | success 2 | 64.337 | 66.461 | 3.0 | 0.212 | 0.304 | 0.0 | 0.0 | A 2 | 2/2 | 330.95 | FINAL_CHIRAL_BOUNDS 40, ETK_MINIMIZATION 3, CHECK_CHIRAL_CENTERS2 1 |
| `8FLQ_P-mut5-tpl [A-fast]` | 2 | success 2 | 24.207 | 25.817 | 3.0 | 0.251 | 0.305 | 0.0 | 0.0 | A 2 | 2/2 | 330.7 | FINAL_CHIRAL_BOUNDS 2, FIRST_MINIMIZATION 1 |
| `8FLQ_P-mut5-tpl [A-thorough]` | 2 | success 2 | 176.629 | 177.242 | 5.0 | 0.201 | 0.3 | 0.0 | 0.0 | A 2 | 2/2 | 330.95 | FINAL_CHIRAL_BOUNDS 108, ETK_MINIMIZATION 18, CHECK_CHIRAL_CENTERS2 12 |
| `8FLQ_P-mut5-tpl [B-bounds]` | 2 | success 2 | 150.673 | 238.63 | 1.5 | 1.667 | 4.043 | 6.5 | 0.0 | B 2 | – | 354.3 | FIRST_MINIMIZATION 7, EXCEEDED_TIMEOUT 2, MINIMIZE_FOURTH_DIMENSION 1 |
| `8FLQ_P-mut5-tpl [B-fast]` | 2 | success 2 | 58.669 | 62.167 | 1.0 | 0.0 | 1.989 | 0.5 | 0.0 | B 2 | – | 353.55 | – |
| `8FLQ_P-mut5-tpl [B-thorough]` | 2 | success 2 | 57.811 | 60.863 | 1.0 | 0.0 | 1.989 | 0.5 | 0.0 | B 2 | – | 353.95 | – |
