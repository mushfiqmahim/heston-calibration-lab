# Heston Calibration Lab

**Which option quotes actually pin down a stochastic-volatility model, and how much pricing uncertainty is left after you calibrate?**

This repository implements Heston option pricing and calibration in Python and uses it to study that question on synthetic data, official Cboe sample option chains, and a July–December 2022 SPX option sample.

## Key results

**1. Spreading quotes across maturities sharply reduces out-of-sample pricing error on real SPX data.**
With the same 48-quote budget, calibrating only to maturities of 90 days or less was compared against spreading the quotes across the full maturity range. The rules were fixed on July–August data before the September–December test was run.

| Test (Sep–Dec 2022, 84 trading days) | Short maturities only | Spread across maturities |
|---|---:|---:|
| SPX AM held-out midpoint RMSE (index points) | 8.07 | 2.07 |
| Whole held-out expiry, interior target | 7.66 | 1.87 |
| Whole held-out expiry, longest eligible expiry | 19.07 | 6.42 |

Error fell on all 84 days in the main test (95% block-bootstrap interval for the difference: 3.75 to 8.38 index points). On two official Cboe sample dates (1,516 usable contracts), the same comparison reduced held-out RMSE from 5.24 to 1.15 (2016) and from 5.26 to 2.06 (2023). See [SPX 2022 results](docs/SPX_2022_RESULTS.md), [whole-expiry follow-up](docs/SPX_EXPIRY_FOLLOWUP.md) and [Cboe validation](docs/CBOE_VALIDATION.md).

**2. Short-dated options cannot identify long-run variance.**
Take two Heston models with the same initial variance, vol-of-vol and correlation that differ only in mean reversion and long-run variance, chosen so their initial variance drift matches. Their vanilla prices differ only at order T² as maturity T → 0. In a concrete example, nine one-day options differ in price by at most about $0.000016, while the two models' one-year variance-swap strikes imply volatilities of 22.97% and 21.37%. The order is sharp: T² for nonzero correlation and T^(5/2) for zero correlation. See [theory](docs/THEORY.md) and [sharp rate](docs/SHARP_RATE.md).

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
| `hestonlab/interval_pricing.py`, `interval_ad.py`, `joint_quote_bounds.py`, `enclosed_fourier.py` | Interval-arithmetic price enclosures and Fourier error bounds |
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
| [CONFIDENCE](docs/CONFIDENCE.md) · [BOX_CONFIDENCE](docs/BOX_CONFIDENCE.md) · [INTERVAL_CERTIFICATION](docs/INTERVAL_CERTIFICATION.md) · [FOURIER_ERROR](docs/FOURIER_ERROR.md) | Confidence sets and numerical error bounds |
| [PAIR_DESIGN](docs/PAIR_DESIGN.md) · [FINDINGS](docs/FINDINGS.md) | Quote-selection designs and misspecification |
| [MANUSCRIPT](docs/MANUSCRIPT.md) · [LITERATURE_REVIEW](docs/LITERATURE_REVIEW.md) · [EMPIRICAL_PROTOCOL](docs/EMPIRICAL_PROTOCOL.md) | Draft write-up, prior work and planned multi-year study |
| [RESEARCH_LOG](docs/RESEARCH_LOG.md) | Every experiment in the order it was run |

## Limitations

- The empirical evidence is one half-year SPX sample plus two Cboe demonstration dates, not a multi-year licensed panel.
- The comparison changes maturity coverage and strike sampling together, so the gain cannot be attributed to maturity spread alone.
- The proofs are working derivations that still need independent review.
- Interval-arithmetic enclosures depend on mpmath's experimental interval backend and are not yet a global confidence set.
- This is research code, not a production pricer or trading system.
