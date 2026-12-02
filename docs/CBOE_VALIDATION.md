# Empirical demonstration using official Cboe samples

## Provenance and allowed scope

The raw archives were downloaded through the public **Download sample**
links on Cboe DataShop. Both were free demonstrations rather than
licensed representative historical panels. The modern accompanying
readme explicitly says samples are for demonstration and may be
incomplete. The validation is a two-date demonstration, not a broad
empirical study or publication-ready licensed dataset.

| Sample date | Official product page | Raw archive SHA-256 |
|---|---|---|
| 2016-01-04 | [Legacy index EOD summary](https://datashop.cboe.com/end-of-day-options-summary) | e7e2a0c075e8783551f3b107d45b94716f67d14c46e29c6b572d492a0c896590 |
| 2023-08-25 | [Option EOD summary](https://datashop.cboe.com/option-eod-summary) | 981be1aafe6970e798d5be42f049e6c5b6e507f01cb1509ab513e9bc2e08da24 |

No raw vendor data or individual quote records are committed.
The repository contains code, checksums, fit parameters and aggregate
diagnostics for private research. Re-download the official sample to
reproduce; obtain appropriate data use and publication rights before
distributing data or relying on it for a public manuscript.

The first archive contains 7,168 SPX/SPXW records. The second selected
historical/CGI demonstration file contains 32,672 records across SPX,
VIX, SPY and TSLA, of which 19,366 are SPX/SPXW.

## Filters and evaluation

Use only the standard SPX root (including standard LEAP series) to
avoid mixing traditional AM with SPXW PM settlement conventions.
Cboe identifies SPX as [European exercise and cash settled](https://www.cboe.com/tradable-products/sp-500/spx-options/).
The legacy sample supplies last bid and ask and underlying close;
the modern study uses the 15:45 bid/ask and active index level in
the historical/CGI sample version. Approximate time to maturity by
calendar days/365, ignoring the within-day time difference to
settlement. Keep maturities from 0.25 to 2 years, strikes from
0.70 to 1.30 times the index, positive uncrossed quotes and
relative bid-ask width no more than 50% of midpoint.

Pair calls and puts at each maturity and strike. Every fourth
paired strike (starting with the third) is assigned to an
immutable holdout before parity estimation. Estimate forward and
discount per expiry using robust weighted training-only put-call
parity; convert OTM puts to call-equivalent prices and normalize by
discount times forward. Quote half-spreads are used as weights
with numerical floors, not treated as Gaussian error standard
deviations. Inside-spread rates use the actual half-spreads
(conditional on estimated parity carry).

Common held-out strikes are evaluated for all models. Short Heston
uses only training maturities up to 0.5 years; full Heston uses all
training maturities. Both use the training-derived forward and
discount curve, including longer maturities: the short restriction
is on shape calibration, not all market information. Benchmarks
are Black-Scholes with one constant volatility, or an independently
fit volatility at each maturity. All models use the same price
weights and held-out contracts. No temporal forecast is claimed.

## Results

| Date | Final usable quotes | Train | Held out | Maturities |
|---|---:|---:|---:|---:|
| 2016-01-04 | 288 | 218 | 70 | 7 |
| 2023-08-25 | 1,228 | 920 | 308 | 12 |

Common holdout RMSE (SPX index points, not dollar-contract P&L):

| Model | 2016 | 2023 |
|---|---:|---:|
| Short-panel Heston | 5.2391 | 5.2565 |
| Full-panel Heston | 1.0990 | 2.0505 |
| Constant-vol Black-Scholes | 23.5835 | 34.8849 |
| Maturity-specific flat-vol Black-Scholes | 22.9159 | 33.5281 |

Full calibration reduced held-out RMSE relative to short calibration
by 79.0% and 61.0%, respectively. Those comparisons confound total
number of observations and maturity coverage.

The equal-count analysis instead fixes the short-panel budget (55
and 430 training quotes) and randomly chooses one contract from each
of that many contiguous maturity/strike strata of the full training
set, using five fixed-seed draws. Mean held-out RMSE is 1.1541
(range 1.1178–1.1875) and 2.0574 (range 2.0093–2.0915). All
twelve equal-budget fits report convergence. This shows that
cross-maturity allocation improves observed extrapolation on these
two dates, without adding observations. It is not a causal finding
or universal trading claim.

The 2023 short fit hits the vol-of-vol upper bound, and the full
Heston fit lies inside the observed half-spread for only about 15%
of common holdout contracts. The model remains misspecified,
quote noise may be non-Gaussian and correlated, and parity carry is
estimated. Excellent improvement over flat-vol benchmarks is not
evidence of adequacy or executable pricing profitability.

The interval engine checks a deliberately selected held-out spread
miss on each date: the contract with the largest index-point
excess beyond its observed bid/ask band. Enclosing the price over
all five parameters within relative half-width 1e-5 of the full
fit still leaves the complete price box separated from the band
by at least 1.0203 points (2016) and 6.6078 points (2023),
conditional on fixed normalized bid/ask and carry values and the
interval backend. This rules out small numerical or parametric
perturbations as explanations for those particular misses. It is
a descriptive selected witness, not a formal model-rejection test,
and does not rule out larger parameter changes or carry error.

![Aggregate held-out pricing comparison](../results/cboe_validation.png)

## Variance target and descriptive profile

The full and short model fair 1-year expected variance strikes
are 0.050583 and 0.050029 in 2016, and 0.039488 and 0.035943 in
2023. They are model-implied values, not observations of realized
variance or traded variance swap strikes.

Fix kappa at nine predetermined relative values around each reference
fit (clipped to the research parameter box), reoptimize the four
remaining coordinates, then retain witnesses within 1.05 times the
reference weighted squared loss. This is a descriptive tolerance—not
a confidence region. Observed witness intervals:

| Date | Short panel | Full panel |
|---|---|---|
| 2016-01-04 | [0.049809, 0.050267] | [0.050467, 0.050703] |
| 2023-08-25 | [0.035330, 0.036330] | [0.039340, 0.039652] |

The sampled ranges shrink, but differ in level. Since these are
feasible inner witnesses, neither interval is a certified global
range; their disjointness does not establish disjoint full
calibration sets. Absolute fit deterioration and cross-maturity
prediction errors remain informative independent of that limitation.

## Reproduce

Download the two archives from the product pages above. Run:

    python -m research.cboe_sample /path/to/legacy.zip
    python -m research.cboe_sample /path/to/modern.zip --modern
    python -m research.cboe_equal_budget /path/to/legacy.zip /path/to/modern.zip
    python -m research.cboe_variance_profile /path/to/legacy.zip /path/to/modern.zip
    python -m research.cboe_interval_check /path/to/legacy.zip /path/to/modern.zip
    python -m research.cboe_box_witness /path/to/legacy.zip /path/to/modern.zip
    python -m research.plot_cboe_validation

Results are aggregate-only JSON. The interval check evaluates
two representative held-out contracts per date at fixed fitted
parameters and carry estimates. A separate mathematical certificate
does not certify the fitted parameters or the market observation model.
