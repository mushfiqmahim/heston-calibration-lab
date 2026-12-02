# Market calibration protocol

Real-market analysis requires a legally usable, synchronous European-style
option snapshot. An SPX chain is a candidate; do not use American equity
or ETF options as if they were European. Do not upload restricted data to
the repository.

The importer requires a single snapshot in CSV format:

    maturity,strike,type,bid,ask
    0.25,100,C,4.75,4.85

The illustrative row is not a historical market quote. Maturity is a year
fraction, type C or P, prices and strikes in the same units. Supply both
calls and puts on multiple strikes and expiries, using consistent settlement
times and quote timestamps. Do not mix AM- and PM-settled expiry series.

Run:

    python -m research.market_fit /path/to/your_snapshot.csv --output market_fit.json

Filtering requires finite positive uncrossed quotes, maturities 0.25 to 2
years, and normalized strikes between 0.7 and 1.3. Every fourth sorted
paired strike (starting with the third) is held out **before** forward and
discount estimation. At least five remaining paired strikes per expiry
are required. Robust weighted put-call parity estimates discount D and
forward F on the training pairs. Use the put for K<F and call otherwise,
convert to a call by parity, and scale by DF. This allows the same five
risk-neutral Heston parameters to be fitted to normalized prices across
expiries, with curve effects removed. Quote half-spreads are weight scales,
not measured error standard deviations.

The report includes parity-fit residuals, forward and discount estimates,
training and held-out price errors, and per-contract predictions. This is
a single-snapshot interpolation test, not a temporal out-of-sample forecast
or model of executable P&L. A synthetic round-trip test confirms parameter
recovery with nonzero dividends and independently held-out strikes.
This note originally excluded shorter maturities pending quadrature stress
tests; those tests are now in results/quadrature_stress.csv (down to T = 0.05),
and the SPX studies use maturities from 21 days with refined quadrature; the report includes the discrepancy
between 320-node and 640-node quadrature at the fitted parameters. Market
fits use 320 nodes with cutoff 360 rather than the original experiment's
160 nodes with cutoff 180.

Potential data sources:

* [Cboe DataShop option quote intervals](https://datashop.cboe.com/option-quote-intervals)
* [Historical Option Data sample files](https://historicaloptiondata.com/sample-files/)
* An authorized institutional OptionMetrics subscription if available.

Verify license, timestamp convention and European exercise style before
using any dataset. No raw external market quotes are included in the
repository. See [Cboe validation](CBOE_VALIDATION.md) for the two-date
demonstration using publicly downloadable official samples.
