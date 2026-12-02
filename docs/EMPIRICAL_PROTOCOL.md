# Pre-specified multi-year market validation protocol

Status: proposed, not executed. The existing two Cboe demonstration dates are not a representative panel. No paid data or license has been acquired.

## Data acquisition

Seek licensed daily SPX European option quotes through OptionMetrics IvyDB US (WRDS) or an equivalent exchange-licensed historical dataset. Confirm institutional access, research use, and aggregate publication permissions before ingestion. Required fields: date and timestamp, option root and settlement convention, expiry, strike, call/put flag, bid and ask, underlying level, rates, dividends or forwards, volume and open interest when available. Record vendor version, entitlements and extraction query. Do not commit restricted raw data or redistribute it.

## Sampling and integrity

* Target 2010–2025 monthly snapshots, fixed in advance (first eligible trading day of each month); include crisis and ordinary periods without selecting on outcomes. Record missing dates rather than substituting after seeing performance.
* Use a fixed quote observation time and consistent AM/PM expiry convention. Filter crossed, nonpositive and stale quotes; document each filter and sensitivity. Estimate forward/discount by parity using matched contracts, with robustness to externally sourced curves.
* Split by date into protocol-development period 2010–2018, validation 2019–2022 and untouched test 2023–2025. The two demonstration dates are excluded from final test aggregation. Freeze numerical settings and quote selection before test evaluation.
* Within each date, assign a deterministic common holdout stratified by expiry and moneyness. Training comparisons use identical eligible contracts and quote budgets; prevent repeated-contract or expiry leakage. Report short-only, maturity-spread, D-optimal and all-training Heston; include flat-per-maturity Black–Scholes and a flexible smile benchmark if identifiable from training.

## Outcomes and inference

Primary outcome: date-level paired difference in holdout RMSE (index points) between short-only and maturity-spread Heston under the same budget. Secondary outcomes: MAE, spread-normalized error, fraction inside bid–ask, calibration failure rate, parameter/target range, and maturity-stratified error. Report median and interquartile ranges, paired date-level block-bootstrap intervals (prespecified 6-month blocks, sensitivity 3/12), regime splits and all failures. Holdout prices are market proxies, not exact model truth; bid–ask ranges are not Gaussian confidence intervals.

For empirical variance-target precision, compare against a model-free listed-strike variance proxy when feasible, explicitly report truncation, maturity interpolation and liquidity limitations, and do not treat realized variance as the risk-neutral expectation. Estimate quote covariance only with separate information or perform declared noise scenarios; no nominal confidence claims if its calibration is unverified. Report all tests even if maturity spreading underperforms. This is a pricing experiment, not a trading performance backtest.

## Draft institutional access inquiry

Subject: Historical SPX option quote data for undergraduate quantitative research

Hello, I am a Berea College mathematics and quantitative economics student working on a research project on stochastic-volatility calibration. Does Berea have access to OptionMetrics IvyDB US via WRDS, or another historical SPX option-chain database? I am looking for monthly end-of-day option quotes spanning multiple years, including strikes, expirations, bid/ask and underlying and interest-rate information. I would also like to understand what aggregate research results can be published and whether faculty sponsorship is required. Thank you for your guidance.
