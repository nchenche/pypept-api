# SS benchmark (ss-constraints step 5)

Plan: [`../plan.md`](../plan.md) §5 · Status: [`../status.md`](../status.md)

## Runs

| File | What | Command |
|---|---|---|
| [`ss-2026-12-01.md`](ss-2026-12-01.md) (`.json`) | Full grid: 32 cases (L10/20/30/40 × {disulfide, none} × {H, E, capH, halfH}) × `SS-legacy`, `SS-ideal` × seeds 1–2; 128 runs, 16 parallel, 1800 s cap, commit `e79ba83`, idle 32-core host | `python scripts/bench_embedding.py run --label ss --filter '^ss-' --scenarios SS-legacy,SS-ideal --seeds 2 --jobs 16 --max-wall 1800 --out docs/dev/work/ss-constraints/bench/ss-2026-12-01.json` |
| [`ss-l10-recheck-2026-12-01.md`](ss-l10-recheck-2026-12-01.md) (`.json`) | Recheck of the two L10 cases that were slower, seeds 3–6 | `... run --label ss-l10-recheck --filter '^ss-L10-ss-(H\|halfH)$' --scenarios SS-legacy,SS-ideal --seeds 4 --seed-base 3 --jobs 16 --max-wall 300 --out ...` |

## Verdict (plan §5): PASS, with two readings recorded (decision Q8)

| # | Criterion | Result |
|---|---|---|
| 1 | Success: every case legacy embeds also embeds | pass. Only `ss-L40-noss-E` (study F7, exempt) fails in `SS-ideal` (0/2; legacy 1/2, at 1777 s). Legacy fails 4 runs that `SS-ideal` embeds (L30-ss-capH, L40-noss-H/capH/halfH). |
| 2 | Time: median ≤ legacy on every case; ≥ 1.5× on the median of L ≥ 30 | median speedup on L ≥ 30: **2.25×**. Strictly fails on 3 cases: `ss-L10-ss-H` (4.94 vs 4.59 s) and `ss-L10-ss-halfH` (4.23 vs 4.13 s) — the 4-seed recheck gives ideal faster on both (medians ≈ 3.4 vs 8.2 s and 3.2 vs 4.9 s), so read as noise; and `ss-L40-noss-E` (F7, both at the cap). |
| 3 | Helix geometry on kept segments: ≥ 90% O···N in 2.7–3.3 Å; φ/ψ MAE ≤ 5° | pass: **502/502** (legacy 104/592 = 17.6%); φ/ψ MAE **0.0°** (legacy 28.4°). |
| 4 | 0 inverted stereocentres; clash median ≤ legacy | pass: 0 runs with an inverted stereocentre (legacy: **22/59** successful runs); heavy-atom clash median **1** (legacy 4). |

## Observations

- No-disulfide L40 helices: 107–120 s (`SS-ideal`) versus 1/2 success at ~1750 s (`SS-legacy`).
- With a disulfide, the in-loop segment is always dropped as `conflict` (a helix or strand of 4–20
  residues cannot close a disulfide between its ends); the first residue (before Cys) is `too_short`.
  For `halfH` with a disulfide nothing is kept, so the job embeds without SS constraints (φ/ψ "–").
  Legacy does not hold these residues either (φ/ψ MAE 38–87° on the disulfide cases).
- `ss-L30-noss-H`: 129.5 vs 134.1 s — the smallest gain at L ≥ 30 (one ideal seed took longer).
