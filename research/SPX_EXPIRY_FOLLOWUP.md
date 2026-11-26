# Whole-expiry SPX AM holdout

This is a follow-up on the same HistoricalData.net 2022 archive, after the
original strike-level split results were known. July–August is used to
check the implementation and September–December is used for the follow-up.

The analysis inherits the verified archive, calendar, AM settlement
clock, 3% discounting, reference parity rule, pricing engine, optimizer
starts and budget from [the original protocol](SPX_2022_PROTOCOL.md).
Eligible expiries have at least one eligible nonreference training quote.
Each date supplies two independent folds. The interior fold holds out the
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
last two for the terminal target. Target quote levels enter the latter
rule's scoring only, although reported results remain conditional on the
same target eligibility and score-panel selection as the main rule.
Identical fits are reused for both scoring rules. An out-of-range
forward, optimizer failure, nonfinite price, or coarse-versus-refined
discrepancy above 0.05 index points prevents a paired score.

Metrics are equal-weight daily mean midpoint RMSE, bid–ask-distance
RMSE and interval hit rate, with circular paired date bootstrap.
The source provides no quote-update times. This is same-day pricing.

```sh
OPENBLAS_NUM_THREADS=1 python -m research.spx_expiry /tmp/options_sample_2022H2.zip development --workers 7 --output /tmp/spx_expiry_development.json
OPENBLAS_NUM_THREADS=1 python -m research.spx_expiry /tmp/options_sample_2022H2.zip followup --workers 7 --output /tmp/spx_expiry_followup.json
```
