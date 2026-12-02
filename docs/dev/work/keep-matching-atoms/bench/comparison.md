# Embedding benchmark comparison

- `kma-before`: kma-before.json (commit `5975394`, embed params `null`)
- `kma-after`: kma-after.json (commit `4232f43`, embed params `null`)

Cells: successes/runs, median time (s; timed-out runs count as the wall limit).

| Case | kma-before | kma-after |
|---|---|---|
| `L10-native-tpltrans [A-default]` | 2/2, 1 | 2/2, 1 |
| `L10-native-tplcis [A-default]` | 2/2, 1 | 2/2, 1 |
| `L10-mut1-tpltrans [A-default]` | 2/2, 7 | 2/2, 7 |
| `L10-mut3-tpltrans [A-default]` | 2/2, 26 | 2/2, 27 |
| `L10-mut3-tplcis [A-default]` | 2/2, 27 | 2/2, 27 |
| `L10-mut5-tpltrans [A-default]` | 2/2, 34 | 2/2, 28 |
| `L20-native-tpltrans [A-default]` | 2/2, 3 | 2/2, 4 |
| `L20-native-tplcis [A-default]` | 2/2, 4 | 2/2, 4 |
| `L20-mut1-tpltrans [A-default]` | 2/2, 10 | 2/2, 10 |
| `L20-mut3-tpltrans [A-default]` | 2/2, 44 | 2/2, 45 |
| `L20-mut3-tplcis [A-default]` | 2/2, 45 | 2/2, 44 |
| `L20-mut5-tpltrans [A-default]` | 2/2, 84 | 2/2, 77 |
| `L30-native-tpltrans [A-default]` | 2/2, 10 | 2/2, 9 |
| `L30-native-tplcis [A-default]` | 2/2, 10 | 2/2, 10 |
| `L30-mut1-tpltrans [A-default]` | 2/2, 14 | 2/2, 14 |
| `L30-mut3-tpltrans [A-default]` | 2/2, 74 | 2/2, 74 |
| `L30-mut3-tplcis [A-default]` | 2/2, 82 | 2/2, 82 |
| `L30-mut5-tpltrans [A-default]` | 2/2, 98 | 2/2, 100 |
| `L40-native-tpltrans [A-default]` | 2/2, 22 | 2/2, 20 |
| `L40-native-tplcis [A-default]` | 2/2, 16 | 2/2, 16 |
| `L40-mut1-tpltrans [A-default]` | 2/2, 23 | 2/2, 24 |
| `L40-mut3-tpltrans [A-default]` | 2/2, 72 | 2/2, 63 |
| `L40-mut3-tplcis [A-default]` | 2/2, 52 | 2/2, 56 |
| `L40-mut5-tpltrans [A-default]` | 2/2, 90 | 2/2, 95 |
| `8FLQ_P-native-tpl [A-default]` | 2/2, 27 | 2/2, 28 |
| `8FLQ_P-mut1-tpl [A-default]` | 2/2, 35 | 2/2, 35 |
| `8FLQ_P-mut3-tpl [A-default]` | 2/2, 37 | 2/2, 37 |
| `8FLQ_P-mut5-tpl [A-default]` | 2/2, 44 | 2/2, 46 |
