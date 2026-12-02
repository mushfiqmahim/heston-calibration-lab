# Heston Calibration Lab

**If you can fit a stochastic-volatility model to only a fixed number of option quotes, which quotes should you use, and how much pricing uncertainty is left?**

A Python Heston pricer and calibrator (cross-checked against an independent second pricer; 46 tests), studied on synthetic data, two official Cboe sample dates and a July–December 2022 SPX option sample.

**Headline:** with the same 48-quote budget, spreading calibration quotes across maturities instead of using only 21–90-day options cut same-day held-out SPX pricing error from **8.07 to 2.07 index points** (midpoint RMSE, September–December 2022), lower on **all 84 test days**. The rules were locked on July–August data before the test period was run. It is a trade-off: spreading wins at maturities the short-only fit never saw, but costs accuracy at 90 days and below. This is a same-day pricing test, not a trading or hedging backtest.

![Held-out pricing error on the Cboe sample dates](results/cboe_validation.png)

*Held-out RMSE on the two Cboe demonstration dates, which use a different design from the SPX 2022 study (details below).*

## Key results

**1. Spreading a fixed quote budget across maturities sharply reduces same-day held-out pricing error on real SPX data.**
With the same 48-quote budget, calibrating only to maturities of 21–90 calendar days was compared against spreading the quotes across the full eligible range (up to 550 days). The main-test rules were locked on July–August data before the September–December test was run. The whole-expiry rows come from a follow-up designed after the main results were known; its code was committed before its own September–December run, and the target expiry's forward is estimated from other expiries only. In the interior fold only the short-only arm extrapolates; in the longest-expiry fold both arms do.

| Test (Sep–Dec 2022, 84 trading days) | Short maturities only | Spread across maturities |
|---|---:|---:|
| SPX AM held-out midpoint RMSE (index points) | 8.07 | 2.07 |
| Whole held-out expiry, interior target (median 142 days) | 7.66 | 1.87 |
| Whole held-out expiry, longest eligible (median 173 days) | 19.07 | 6.42 |

SPX AM midpoint RMSE was lower for the spread arm on all 84 test days (five-day block-bootstrap 95% interval for the difference: 3.75 to 8.38 index points). The separate SPXW PM sensitivity showed a smaller gain (3.20 to 2.10, lower on 81 of 84 days). Fitted prices fell inside the quoted bid–ask spread for only about 18–19% of AM held-out quotes in both arms.

[Follow-up analyses](docs/SPX_FOLLOWUPS.md), added after the locked results were known, score both arms on the same contracts by maturity:

| Held-out maturity | Short only (index pts / vol pts) | Spread (index pts / vol pts) | Spread better on |
|---|---:|---:|---:|
| ≤ 90 days | **0.63** / **0.32** | 1.27 / 0.46 | 2 of 84 days |
| 90–180 days | 6.47 / 0.79 | **1.73** / **0.22** | 84 of 84 days |
| > 180 days | 33.37 / 2.38 | **6.89** / **0.46** | 23 of 23 days |

So spreading the budget roughly doubles error at short maturities and cuts it by a factor of about four beyond 90 days. The overall gain also holds in implied-volatility terms (0.82 to 0.39 vol points), and it is essentially unchanged when discount rates are estimated from put–call parity instead of fixed at 3%, or when the parameter bounds are widened. This result is also not a test of the T → 0 theory in result 2: the short-only fit's extrapolation errors may reflect Heston's known difficulty fitting the whole maturity term structure (misspecification) as much as weak identification.

On two official Cboe sample dates (1,516 usable quotes), a similar equal-count comparison reduced mean held-out RMSE from 5.24 to 1.15 (2016) and from 5.26 to 2.06 (2023). That comparison used a different design: short-only meant maturities up to 0.5 years, the budget matched the short panel (55 and 430 quotes), and the spread arm was averaged over five random stratified draws. See [SPX 2022 results](docs/SPX_2022_RESULTS.md), [whole-expiry follow-up](docs/SPX_EXPIRY_FOLLOWUP.md) and [Cboe validation](docs/CBOE_VALIDATION.md).

**2. Noisy short-dated quotes carry almost no information about long-run variance.**
Take two Heston models with the same initial variance, vol-of-vol and correlation that differ only in mean reversion and long-run variance, chosen so their initial variance drift matches. Their vanilla prices differ by at most order T² as maturity T → 0. In a concrete example, nine one-day options differ in price by at most about $0.000016 on a $100 underlying (computed numerically), while the two models' one-year variance-swap strikes imply volatilities of 22.97% and 21.37%. Over a near-money strike window scaled by √T (|log(K/S₀)| ≤ L√T), the largest call-price gap is of exact order T² when ρ ≠ 0 and T^(5/2) when ρ = 0 (working proof). With ρ ≠ 0 the T² term is a skew effect that vanishes at the money and appears consistent with known small-time implied-volatility expansions (Forde–Jacquier–Lee 2012); the self-contained coupling proof, not the rate itself, is the contribution here. Given the exact call curve at every strike for all maturities near zero, short maturities would still identify all five parameters; the obstruction is quote noise. See [theory](docs/THEORY.md) and [sharp rate](docs/SHARP_RATE.md).

![Short-maturity identification](results/short_maturity.png)

**3. Some ideas did not work, and are reported as such.**
Choosing quotes to target a specific exotic payoff (c-optimal design) did not beat a simple uniform strike/maturity grid for Asian option valuation, and an ensemble version did not win consistently either. See the [research log](docs/RESEARCH_LOG.md).

## What the code does

| Module | Purpose |
|---|---|
| `hestonlab/pricing.py` | Heston European calls via characteristic-function quadrature; Black–Scholes benchmark; Monte Carlo paths for Asian and barrier payoffs; variance swaps |
| `hestonlab/reference.py` | Independent Riccati ODE + Lewis inversion pricer used to cross-check `pricing.py` |
| `hestonlab/calibration.py` | Bounded multistart least-squares calibration, Jacobians and information-based quote selection |
| `hestonlab/market_data.py` | Turns paired call/put snapshots into forward-normalized quotes and runs holdout fits |
| `hestonlab/identifiability.py` | Finite-sample identifiability bounds and recovery of parameters from short-maturity derivatives |
| `hestonlab/uncertainty.py`, `box_confidence.py` | Confidence regions for parameters and projected price ranges |
| `hestonlab/interval_pricing.py`, `interval_ad.py`, `joint_quote_bounds.py`, `enclosed_fourier.py` | Interval-arithmetic price enclosures (`interval_*`, `joint_quote_bounds`) and analytic Fourier truncation/discretization error budgets (`enclosed_fourier`) |
| `hestonlab/pair_design.py` | Mixed-integer programs for choosing quotes that separate candidate models |
| `hestonlab/misspecification.py` | Bates-style jumps for model-risk experiments |
| `hestonlab/sharp_rate.py` | Short-time Riccati expansion behind the sharp-rate result |

Experiment scripts live in `research/` and write their outputs to `results/`. Longer write-ups are in `docs/`.

## Getting started

Requires Python 3.10+.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev,plots]"
python -m pytest -q          # 46 tests: pricing, identifiability bounds, interval enclosures, market-data handling
```

Reproduce a few headline pieces (all synthetic, no data download needed). Research scripts write into `results/` by default, which overwrites the committed outputs, so pass `--output` to a scratch folder where a script supports it:

```bash
python -m research.reference_check       # cross-check the two independent pricers
python -m research.short_maturity        # short-maturity identification example
python -m research.sharp_rate            # sharp T^2 / T^(5/2) separation rates
python -m research.run_experiment --repeats 4 --paths 6000 --output /tmp/hcl-quick   # quick benchmark
```

The market-data experiments need the free vendor samples, which are **not** included in this repository. Download links, checksums and exact commands are in the [SPX 2022 protocol](docs/SPX_2022_PROTOCOL.md) and the [Cboe validation note](docs/CBOE_VALIDATION.md). The synthetic experiment commands are listed in the [research log](docs/RESEARCH_LOG.md#reproduce).

## Documentation

| Note | Contents |
|---|---|
| [METHODOLOGY](docs/METHODOLOGY.md) | Model, pricing and calibration setup |
| [THEORY](docs/THEORY.md) · [SHARP_RATE](docs/SHARP_RATE.md) · [PROOF_AUDIT](docs/PROOF_AUDIT.md) | Identifiability results, proofs and open checks |
| [SPX_2022_PROTOCOL](docs/SPX_2022_PROTOCOL.md) · [SPX_2022_RESULTS](docs/SPX_2022_RESULTS.md) · [SPX_EXPIRY_FOLLOWUP](docs/SPX_EXPIRY_FOLLOWUP.md) · [SPX_FOLLOWUPS](docs/SPX_FOLLOWUPS.md) | 2022 SPX study: locked rules, results and robustness checks |
| [CBOE_VALIDATION](docs/CBOE_VALIDATION.md) · [MARKET_DATA](docs/MARKET_DATA.md) | Official Cboe samples and quote handling |
| [CONFIDENCE](docs/CONFIDENCE.md) · [BOX_CONFIDENCE](docs/BOX_CONFIDENCE.md) ([endpoints](docs/BOX_CONFIDENCE_ENDPOINTS.md), [joint](docs/BOX_CONFIDENCE_JOINT.md), [sweep](docs/BOX_CONFIDENCE_SWEEP.md)) · [INTERVAL_CERTIFICATION](docs/INTERVAL_CERTIFICATION.md) · [FOURIER_ERROR](docs/FOURIER_ERROR.md) | Confidence sets and numerical error bounds |
| [PAIR_DESIGN](docs/PAIR_DESIGN.md) · [FINDINGS](docs/FINDINGS.md) | Quote-selection designs and misspecification |
| [MANUSCRIPT](docs/MANUSCRIPT.md) · [PAPER_PLAN](docs/PAPER_PLAN.md) · [LITERATURE_REVIEW](docs/LITERATURE_REVIEW.md) · [EMPIRICAL_PROTOCOL](docs/EMPIRICAL_PROTOCOL.md) | Draft write-up, prior work and planned multi-year study |
| [RESEARCH_LOG](docs/RESEARCH_LOG.md) | Every experiment in the order it was run |

## Limitations

- The empirical evidence is one half-year SPX sample plus two Cboe demonstration dates, not a multi-year licensed panel.
- Evaluation is same-day pricing of held-out strikes (and, in the follow-up, held-out expiries). It is not a forecast, hedging or trading test. In the main SPX AM test the spread arm saw every scored expiry, while short-only extrapolated for about half of the held-out quotes.
- The comparison changes maturity coverage and strike sampling together, so the gain cannot be attributed to maturity spread alone. Both arms use the same per-expiry parity forwards, including at expiries beyond the short-only training range.
- The headline metric is in index points, which weights long-dated, high-vega contracts most heavily; implied-volatility errors are reported in the [follow-up analyses](docs/SPX_FOLLOWUPS.md), which were added after the locked results were known.
- In the SPX AM test, 22 of 84 short-only fits (and 17 spread fits) ended on a parameter bound. Widening the bounds removes most of these without changing the result.
- The locked test fixes discounting at an illustrative 3%, although USD short rates rose sharply during the sample; estimating discount factors from put–call parity (median implied rate 4.5%) leaves the result essentially unchanged. The vendor files have no quote-update timestamps, so quote synchronicity cannot be verified. Most fitted prices still lie outside the quoted bid–ask spread.
- The proofs are working derivations that still need independent review. Novelty relative to the Heston short-time asymptotics literature (e.g. Forde–Jacquier–Lee 2012) is not established.
- Interval-arithmetic enclosures depend on mpmath's experimental interval backend and are not yet a global confidence set.
- This is research code, not a production pricer or trading system.

## License

Code is released under the [MIT License](LICENSE).

## Data sources

SPX 2022 data: [HistoricalData.net](https://historicaldata.net/) free July–December 2022 options sample. Validation samples: [Cboe DataShop](https://datashop.cboe.com/) free end-of-day demonstration files. No raw vendor data is included in this repository, only code and aggregate results; each dataset remains subject to its provider's terms.
