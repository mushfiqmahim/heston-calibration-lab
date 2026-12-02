# SPX 2022 matched-count calibration pilot

The July–August development phase and the September–December test phase are defined in the [locked protocol](SPX_2022_PROTOCOL.md). The analysis code and rules were committed locally at `2bf8ac7d4ef7f94fb461e6ec195339f79812672e` before the test command started. The same source tree is recorded on GitHub at `f0498f0e6681712e679bfbca6a81e35be6e9c322`.

## Development checks

All 43 dates produced eligible fits for both roots. For primary SPX AM, the mean of daily RMSEs was 14.02 for short-only and 5.50 for maturity-spread, on 11,147 common held-out quotes. Mean daily spread-hit rates were 19.83% and 16.96%. The design and both metrics were retained for the test phase. July 15 reproduced the 6,343 basic AM quotes. At all three illustrative rates (2%, 3%, 4%), the ten near-spot reference intervals had a nonempty intersection for each of August 19, September 16 and October 21 expiries.

## Locked September–December test

Both series had 84/84 usable paired dates, with 19,052 common held-out AM quotes and 48,574 PM quotes. The metrics average daily values, giving each session equal weight. A positive paired difference means higher values for short-only. For the two error measures, lower is better. For inside-spread frequency, higher is better. Bootstrap intervals use the pre-specified five-session block.

| Series and metric | Short-only | Maturity-spread | Paired difference | 95% block interval |
|---|---:|---:|---:|---:|
| SPX AM midpoint RMSE | 8.072 | 2.073 | +6.000 | [3.753, 8.379] |
| SPX AM bid–ask-distance RMSE | 7.691 | 1.699 | +5.991 | [3.794, 8.387] |
| SPX AM inside bid–ask | 19.24% | 18.29% | +0.96 pp | [−1.60, 3.84] pp |
| SPXW PM midpoint RMSE | 3.197 | 2.099 | +1.098 | [0.797, 1.404] |
| SPXW PM bid–ask-distance RMSE | 2.911 | 1.841 | +1.070 | [0.764, 1.393] |
| SPXW PM inside bid–ask | 12.01% | 15.06% | −3.04 pp | [−4.27, −1.87] pp |

AM midpoint RMSE fell on all 84 dates, by 74.3% relative to the short-only mean. Three- and ten-session blocks give AM midpoint difference intervals of [4.21, 7.98] and [3.26, 8.88]. AM band-distance intervals also remain above zero. The AM spread-hit difference is small and its interval straddles zero. The PM comparison lowered daily midpoint RMSE on 81 dates. See the [machine-readable results](../results/spx_2022_aggregate.json) for all block sensitivities and date counts.

### Errors by relationship to training expiries

Cells show mean daily midpoint RMSE in index points and the total count of held-out observations in that group. A dash indicates no observations. Each arm defines its own maturity groups, so cross-arm comparisons within a column can involve different contracts.

| Series and arm | Same training expiry | Unseen expiry inside training range | Outside training range |
|---|---:|---:|---:|
| SPX AM short-only | 0.630 (9,325) | — | 10.773 (9,727) |
| SPX AM maturity-spread | 2.073 (19,052) | — | — |
| SPXW PM short-only | 1.558 (34,289) | 0.949 (50) | 5.270 (14,235) |
| SPXW PM maturity-spread | 2.061 (48,050) | 3.455 (524) | — |

The AM spread arm trained on every scored expiry, with different strikes held out. Nearly half of the AM short-only evaluation involved extrapolation beyond its training range. The result quantifies a pricing benefit from allocating a fixed quote budget across known expiries. The AM design provides no observations of interpolation at an unseen expiry.

### Data and numerical checks

The import verified the archive SHA-256 and all 127 daily manifest hashes, byte counts and parsed row counts across the two runs. The basic AM screen reproduced 811,073 rows. A separate comparison against [Cboe's SPX close history](https://cdn.cboe.com/api/global/us_indices/daily_prices/SPX_History.csv) found agreement to half a cent on all AM dates and five PM discrepancies (September 19, November 16–17, December 5 and December 21). The PM sensitivity uses the AM close only for the near-spot reference selection and plausibility screen, and obtains forwards from PM option quotes.

The test AM reference intersections were nonempty on 637 of 639 included expiry-date combinations. The other two used the preset median fallback. All 1,653 included PM combinations had nonempty intersections. All test dates passed the convergence and refinement rules. The maximum AM holdout refinement discrepancy was 0.00000584 index points. AM parameter bounds were hit on 22 short-only and 17 maturity-spread dates. Because extrapolated long-maturity prices of boundary fits depend on the chosen bounds, short-only extrapolation errors are partly a function of the parameter box. This comparison uses quadrature refinement as a numerical check.

The normal module entry point completed both phases using the repository's bounded optimizer and Heston pricer. All 33 tests then in the suite passed. The daily files have empty quote-update timestamps for these series, so individual quote age and same-time bid/ask parity could not be verified. The archive and contract-level records were kept outside GitHub. Data credit goes to [HistoricalData.net](https://historicaldata.net/samples.html).

## Scope

The comparison measures same-day Heston pricing on dates after development, using a common holdout and 48 training quotes per arm. The shared carry proxy uses separate call/put references at each expiry, including long expiries. A fixed 3% discount convention and unavailable quote-update times limit the interpretation. Any differences reflect the complete sampling and calibration design on this sample, including variation in which strikes the maturity allocation selects. The result does not establish forecast accuracy or executable trading performance.

The related work in the [protocol](SPX_2022_PROTOCOL.md) explains the precedents for parameter confounding, flat calibration objectives and maturity holdouts. The contribution here is the locked matched-count experiment on this archive.

## Follow-up analyses

Post-hoc robustness checks (maturity buckets, implied-volatility errors, parity-estimated discounting and wider parameter bounds) are reported separately in [SPX_FOLLOWUPS.md](SPX_FOLLOWUPS.md).
