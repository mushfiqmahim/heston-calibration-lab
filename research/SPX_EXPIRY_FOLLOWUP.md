# Whole-expiry SPX AM holdout

This is a follow-up on the same HistoricalData.net 2022 archive, after the
original strike-level split results were known. July–August is used to
check the implementation and September–December is used for the follow-up.

The analysis inherits the verified archive, calendar, AM settlement
clock, 3% discounting, reference parity rule, pricing engine, optimizer
starts and budget from [the original protocol](SPX_2022_PROTOCOL.md).
Eligible expiries have at least one eligible nonreference training quote.
Each date supplies two folds that share the same session. The interior fold holds out the
expiry closest to 180 days among eligible expiries beyond 90 days and
shorter than the maximum. The terminal fold holds out the longest eligible
expiry. Require the spread training range to bracket the interior expiry
and lie below the terminal expiry. Short-only always extrapolates.

Remove the entire target expiry from both 48-quote shape-fit pools, then
select ordinal bin midpoints from the remaining short and full maturity
pools. The two folds share the same short fit. The scored contracts are
the nonreference paired strikes within 15% of spot, using puts below
spot and calls otherwise, and applying the same 50% full-spread screen.
The spot-based choice keeps identities fixed across carry rules. The main
rule shares the target expiry's ten reserved near-spot parity pairs across
arms. The stricter rule estimates the target forward by linear interpolation
of log forwards from adjacent eligible expiries, or extrapolation from the
last two for the terminal target. Target-expiry quotes determine common
eligibility and the score panel, and provide the realized labels for
evaluation. Their prices are excluded from the stricter forward
prediction and from both Heston fits.
Identical fits are reused for both scoring rules. An out-of-range
forward, optimizer failure, nonfinite price, or coarse-versus-refined
discrepancy above 0.05 index points prevents a paired score.

Metrics are equal-weight daily mean midpoint RMSE, bid–ask-distance
RMSE and interval hit rate, with circular paired date bootstrap.
The source provides no quote-update times. This is same-day pricing.

## Results

The July–August development run covered all 43 dates. The code and study
rules were committed at `f9392845c5a15fcf74f690f6e875a9f5a20108bf` before
the September–December run. All 84 later dates met the paired scoring
rules under both carry methods and both folds. Metrics are in index points.

| Hidden expiry and forward source | Short RMSE | Spread RMSE | Paired reduction | Five-date block 95% interval |
|---|---:|---:|---:|---:|
| Interior, hidden-expiry parity | 7.70 | 1.89 | 5.81 | [4.22, 7.36] |
| Interior, other expiries only | 7.66 | 1.87 | 5.79 | [4.16, 7.34] |
| Longest eligible, hidden-expiry parity | 19.00 | 6.46 | 12.55 | [7.22, 18.38] |
| Longest eligible, other expiries only | 19.07 | 6.42 | 12.65 | [7.35, 18.47] |

The interior fold scored 8,656 quotes and the longest-eligible fold
scored 7,804. The median target maturities were 142 and 173 days,
respectively (172 and 480 days in development). “Longest eligible”
depends on the screen and each day's listed chain. It does not imply
one-year market validation. On the interior fold, the spread arm
interpolates and the short arm extrapolates. Both extrapolate in the
longest-eligible fold. These are comparisons of the same tested quotes
under different training maturity coverage.

With the stricter forward rule, bid–ask-distance RMSE fell from 7.19 to
1.46 in the interior fold and 18.28 to 5.62 at the longest expiry.
Inside-spread rates rose from 8.15% to 27.82% and from 4.60% to 7.89%,
respectively. Most quotes remain outside their spreads. The median
absolute change in the target forward across rules was 0.60 and 2.07
index points. All four midpoint improvements also have positive
three- and ten-date block interval endpoints.
See [aggregates](../results/spx_expiry_followup.json) for both phases,
all secondary metrics and block-length sensitivities. Raw quotes stay
outside the repository.

```sh
OPENBLAS_NUM_THREADS=1 python -m research.spx_expiry /tmp/options_sample_2022H2.zip development --workers 7 --output /tmp/spx_expiry_development.json
OPENBLAS_NUM_THREADS=1 python -m research.spx_expiry /tmp/options_sample_2022H2.zip followup --workers 7 --output /tmp/spx_expiry_followup.json
```
