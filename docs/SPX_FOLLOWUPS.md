# SPX 2022 follow-up analyses

These checks were added in December 2026 after the [locked test results](SPX_2022_RESULTS.md) were known, in response to review comments. They are post-hoc robustness checks, not confirmatory tests. The locked results are unchanged.

The analysis reuses the original data handling, quote selection and strike holdout from `research/spx_2022.py` on the same 84 September–December SPX AM test dates. Each variant changes one thing:

| Variant | Discounting | Parameter bounds |
|---|---|---|
| Baseline | fixed 3% (as in the locked test) | original |
| Parity discount | per-expiry discount factor from an OLS fit of call-minus-put mid on strike over the ten reference strikes (falls back to 3% if the implied rate is outside −1%…10%) | original |
| Wide bounds | fixed 3% | v0, θ ∈ [0.001, 0.5]; κ ∈ [0.01, 20]; ξ ∈ [0.01, 3]; ρ ∈ [−0.99, 0.99] |

Both arms are scored on the same held-out contracts, overall and by maturity bucket, in index points and in Black implied-volatility points. Bucket means are averages of daily RMSEs; intervals are five-day block-bootstrap 95% intervals for the short-minus-spread difference (positive means the spread arm is better).

Reproduce with `python -m research.spx_followups /path/to/options_sample_2022H2.zip --output results/spx_followups.json --workers 2` (about 15 CPU-minutes). Results: [`results/spx_followups.json`](../results/spx_followups.json).

## Baseline reproduces the locked test

Mean daily held-out RMSE is 8.072 (short-only) and 2.073 (spread), and parameter bounds were hit on 22 and 17 dates, matching the locked test exactly.

## Result by maturity bucket (baseline)

| Held-out maturity | Quotes | Short-only RMSE (index pts) | Spread RMSE | Spread better on | Short-only IV RMSE (vol pts) | Spread IV RMSE |
|---|---:|---:|---:|---:|---:|---:|
| All | 19,052 | 8.07 | 2.07 | 84 / 84 days | 0.82 | 0.39 |
| ≤ 90 days | 9,325 | **0.63** | 1.27 | 2 / 84 days | **0.32** | 0.46 |
| 90–180 days | 7,990 | 6.47 | **1.73** | 84 / 84 days | 0.79 | **0.22** |
| > 180 days | 1,737 | 33.37 | **6.89** | 23 / 23 days | 2.38 | **0.46** |

Intervals for the short-minus-spread difference: ≤ 90 days −0.64 [−0.83, −0.45] index points and −0.14 [−0.18, −0.10] vol points; 90–180 days +4.74 [3.44, 6.15] and +0.57 [0.42, 0.73]; all maturities +6.00 [3.83, 8.39] and +0.44 [0.28, 0.60]. Only 23 test dates had held-out quotes beyond 180 days.

**Interpretation.** Spreading the budget is a trade-off, not a free improvement. At maturities the short-only arm trained on, concentrating all 48 quotes there gives roughly half the error. Beyond 90 days, where the short-only fit must extrapolate, spreading wins on every date. The overall gain also holds on the implied-volatility scale (0.82 to 0.39 vol points, spread better on 81 of 84 days), so it is not only an artifact of measuring in index points.

## Discounting and parameter bounds

| Variant | All: short-only / spread (index pts) | ≤ 90 days | 90–180 days | > 180 days | Boundary hits (short / spread) |
|---|---|---|---|---|---|
| Baseline | 8.07 / 2.07 | 0.63 / 1.27 | 6.47 / 1.73 | 33.37 / 6.89 | 22 / 17 |
| Parity discount | 8.01 / 2.07 | 0.64 / 1.26 | 6.48 / 1.79 | 32.94 / 6.61 | 23 / 21 |
| Wide bounds | 8.31 / 2.07 | 0.62 / 1.27 | 6.70 / 1.72 | 34.07 / 6.89 | 3 / 6 |

The parity rule estimated a discount factor on 99% of expiry-dates, with a median implied rate of 4.5% rather than the fixed 3%. Neither change alters the conclusions: the overall gain, the short-maturity cost and the long-maturity benefit are all within a few percent of baseline. Widening the bounds removes most boundary fits without improving short-only extrapolation, so the extrapolation error is not an artifact of the original parameter box.

## Limitations

These analyses were chosen after seeing the locked results and should be read as robustness checks. They do not separate maturity coverage from strike sampling, and they use the same single half-year sample.
