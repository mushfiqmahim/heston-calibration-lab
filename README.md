# Heston Calibration Lab

**Which option quotes actually pin down a stochastic-volatility model, and how much pricing uncertainty is left after you calibrate?**

This repository implements Heston option pricing and calibration in Python and uses it to study that question on synthetic data, official Cboe sample option chains, and a July–December 2022 SPX option sample.

## Key results

**1. Spreading a fixed quote budget across maturities sharply reduces same-day held-out pricing error on real SPX data, mainly by avoiding maturity extrapolation.**
With the same 48-quote budget, calibrating only to maturities of 90 days or less was compared against spreading the quotes across the full maturity range. The main-test rules were locked on July–August data before the September–December test was run. The whole-expiry rows come from a follow-up designed after the main results were known; its code was committed before its own September–December run, and the target expiry's forward is estimated from other expiries only. In the interior fold only the short-only arm extrapolates; in the longest-expiry fold both arms do.

| Test (Sep–Dec 2022, 84 trading days) | Short maturities only | Spread across maturities |
|---|---:|---:|
| SPX AM held-out midpoint RMSE (index points) | 8.07 | 2.07 |
| Whole held-out expiry, interior target | 7.66 | 1.87 |
| Whole held-out expiry, longest eligible expiry | 19.07 | 6.42 |

SPX AM midpoint RMSE was lower for the spread arm on all 84 test days (five-day block-bootstrap 95% interval for the difference: 3.75 to 8.38 index points). The independent SPXW PM sensitivity showed a smaller gain (3.20 to 2.10, lower on 81 of 84 days). Fitted prices fell inside the quoted bid–ask spread for only about 18–19% of AM held-out quotes in both arms.

On two official Cboe sample dates (1,516 usable quotes), a similar equal-count comparison reduced mean held-out RMSE from 5.24 to 1.15 (2016) and from 5.26 to 2.06 (2023). That comparison used a different design: short-only meant maturities up to 0.5 years, the budget matched the short panel (55 and 430 quotes), and the spread arm was averaged over five random stratified draws. See [SPX 2022 results](docs/SPX_2022_RESULTS.md), [whole-expiry follow-up](docs/SPX_EXPIRY_FOLLOWUP.md) and [Cboe validation](docs/CBOE_VALIDATION.md).

**2. Noisy short-dated quotes carry almost no information about long-run variance.**
Take two Heston models with the same initial variance, vol-of-vol and correlation that differ only in mean reversion and long-run variance, chosen so their initial variance drift matches. Their vanilla prices differ by at most order T² as maturity T → 0. In a concrete example, nine one-day options differ in price by at most about $0.000016 on a $100 underlying, while the two models' one-year variance-swap strikes imply volatilities of 22.97% and 21.37%. For near-money strikes the largest price gap is exactly of order T² for nonzero correlation and T^(5/2) for zero correlation. With exact, noise-free prices, short maturities would still identify all five parameters; the obstruction is quote noise. See [theory](docs/THEORY.md) and [sharp rate](docs/SHARP_RATE.md).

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
python -m pip install -e . pytest
python -m pytest -q          # 40 tests: pricing, identifiability bounds, interval enclosures, market-data handling
```

Reproduce a few headline pieces (all synthetic, no data download needed):

```bash
python -m research.reference_check       # cross-check the two independent pricers
python -m research.short_maturity        # short-maturity identification example
python -m research.sharp_rate            # sharp T^2 / T^(5/2) separation rates
python -m research.run_experiment --repeats 4 --paths 6000   # quick quote-selection benchmark
```

The market-data experiments need the free vendor samples, which are **not** included in this repository. Download links, checksums and exact commands are in the [SPX 2022 protocol](docs/SPX_2022_PROTOCOL.md) and the [Cboe validation note](docs/CBOE_VALIDATION.md). The full list of experiment commands is in the [research log](docs/RESEARCH_LOG.md#reproduce).

## Documentation

| Note | Contents |
|---|---|
| [METHODOLOGY](docs/METHODOLOGY.md) | Model, pricing and calibration setup |
| [THEORY](docs/THEORY.md) · [SHARP_RATE](docs/SHARP_RATE.md) · [PROOF_AUDIT](docs/PROOF_AUDIT.md) | Identifiability results, proofs and open checks |
| [SPX_2022_PROTOCOL](docs/SPX_2022_PROTOCOL.md) · [SPX_2022_RESULTS](docs/SPX_2022_RESULTS.md) · [SPX_EXPIRY_FOLLOWUP](docs/SPX_EXPIRY_FOLLOWUP.md) | 2022 SPX study: locked rules and results |
| [CBOE_VALIDATION](docs/CBOE_VALIDATION.md) · [MARKET_DATA](docs/MARKET_DATA.md) | Official Cboe samples and quote handling |
| [CONFIDENCE](docs/CONFIDENCE.md) · [BOX_CONFIDENCE](docs/BOX_CONFIDENCE.md) ([endpoints](docs/BOX_CONFIDENCE_ENDPOINTS.md), [joint](docs/BOX_CONFIDENCE_JOINT.md), [sweep](docs/BOX_CONFIDENCE_SWEEP.md)) · [INTERVAL_CERTIFICATION](docs/INTERVAL_CERTIFICATION.md) · [FOURIER_ERROR](docs/FOURIER_ERROR.md) | Confidence sets and numerical error bounds |
| [PAIR_DESIGN](docs/PAIR_DESIGN.md) · [FINDINGS](docs/FINDINGS.md) | Quote-selection designs and misspecification |
| [MANUSCRIPT](docs/MANUSCRIPT.md) · [PAPER_PLAN](docs/PAPER_PLAN.md) · [LITERATURE_REVIEW](docs/LITERATURE_REVIEW.md) · [EMPIRICAL_PROTOCOL](docs/EMPIRICAL_PROTOCOL.md) | Draft write-up, prior work and planned multi-year study |
| [RESEARCH_LOG](docs/RESEARCH_LOG.md) | Every experiment in the order it was run |

## Limitations

- The empirical evidence is one half-year SPX sample plus two Cboe demonstration dates, not a multi-year licensed panel.
- Evaluation is same-day pricing of held-out strikes (and, in the follow-up, held-out expiries). It is not a forecast, hedging or trading test. In the main SPX AM test the spread arm saw every scored expiry, while short-only extrapolated for about half of the held-out quotes.
- The comparison changes maturity coverage and strike sampling together, so the gain cannot be attributed to maturity spread alone. Both arms share forwards from long-expiry put–call parity.
- Discounting is fixed at an illustrative 3%. The vendor files have no quote-update timestamps, so quote synchronicity cannot be verified. Most fitted prices still lie outside the quoted bid–ask spread.
- The proofs are working derivations that still need independent review. Novelty relative to the Heston short-time asymptotics literature (e.g. Forde–Jacquier–Lee 2012) is not established.
- Interval-arithmetic enclosures depend on mpmath's experimental interval backend and are not yet a global confidence set.
- This is research code, not a production pricer or trading system.

## License

Code is released under the [MIT License](LICENSE).

## Data sources

SPX 2022 data: [HistoricalData.net](https://historicaldata.net/) free July–December 2022 options sample. Validation samples: [Cboe DataShop](https://datashop.cboe.com/) free end-of-day demonstration files. No raw vendor data is included in this repository, only code and aggregate results; each dataset remains subject to its provider's terms.
