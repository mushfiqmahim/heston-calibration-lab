# Beyond calibration: Heston pricing uncertainty

An independent quantitative research project on choosing which European options
to observe when the ultimate goal is valuing a path-dependent derivative.

**Research question:** For a fixed quote budget, can a target-oriented design
reduce uncertainty in arithmetic Asian option valuation relative to conventional
calibration instruments?

This is an exploratory research implementation, not a trading system, a
production pricer, or a claim of novel mathematical theory.

## Main synthetic experiment (48 trials per method)

| Quote selection | Asian valuation RMSE ($) |
|---|---:|
| Uniform strike/maturity grid | 0.03547 |
| Random | 0.03759 |
| Target-oriented (c-optimal) | 0.04127 |
| D-optimal | 0.04506 |
| Near-ATM | 0.04735 |

All 240 final numerical fits reported convergence. The target-oriented
method did **not** beat the uniform grid in this experiment. A paired
stratified bootstrap of its RMSE difference versus the uniform grid gave
the descriptive 95% percentile interval [-0.00571, 0.01777] dollars.
These results motivate studying robustness to weakly identified pilot
calibrations rather than assuming target-specific selection always wins.

![Quote selection benchmark](results/quote_selection.png)

### Exploratory follow-up

A four-scenario ensemble method was evaluated on a separate seed (16 trials
per method). Its Asian valuation RMSE was $0.04650 versus $0.06683 for
single-pilot c-optimal selection, an observed reduction of about 30.4%.
Random selection remained better ($0.03848); the uniform grid was $0.05024.
This small, post-pilot experiment is not confirmatory evidence of superiority.
See [follow-up results](results/ensemble_followup/summary.json).

## Reproduce

Python 3.10+:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
python -m unittest discover -s tests -v
python -m research.run_experiment --repeats 12 --paths 12000
python -m research.analyze
python -m research.profile_calibration
python -m research.barrier_profile
python -m research.convergence
python -m research.run_experiment --ensemble --seed 83912 --repeats 4 --paths 6000 --output results/ensemble_followup
```

For a faster pilot: `python -m research.run_experiment --repeats 4 --paths 6000`.
Outputs include `results/trials.csv`, `results/summary.json`, and two plots.
The same random seed reproduces synthetic quotes and simulation noise.

## Research design

* Semi-analytic Heston European calls via characteristic-function quadrature.
* Box-constrained weighted least squares with multiple starting points.
* Full-truncation Euler Monte Carlo for discretely monitored arithmetic Asian calls.
* Local information matrix in normalized parameter coordinates.
* Equal-budget comparison of random, near-ATM, strike/maturity grid,
  D-optimal and target-oriented c-optimal calibration designs.
* Held-out vanilla pricing, target valuation error, local target uncertainty,
  and optimizer convergence metrics.

See [methodology](research/METHODOLOGY.md) for model, derivation, limitations,
and the planned replication. [Pilot results](results/pilot/summary.json) report
actual executed simulation results, not market returns.

## Initial calibration-risk finding

In one controlled synthetic quote snapshot, a profile over mean reversion
accepted all 36 sampled sparse-panel points under a descriptive loss-increase
threshold of 3.84. With 44 quotes, the accepted profile narrowed to 7 points.
The sampled Asian price range narrowed from about $0.078 to $0.016, while
the sampled down-and-out put range narrowed from about $0.139 to $0.025.
These are observed ranges for a one-dimensional profile, not certified global
pricing bounds or confidence intervals.

![Calibration profile](results/profile.png)

## Repository structure

| Path | Purpose |
|---|---|
| `hestonlab/pricing.py` | European and Asian pricing; Black–Scholes benchmark |
| `hestonlab/calibration.py` | Multistart fitting, sensitivities and design |
| `research/run_experiment.py` | Reproducible synthetic benchmark |
| `research/profile_calibration.py` | Profile-loss experiment |
| `research/barrier_profile.py` | Second path-dependent payoff comparison |
| `research/METHODOLOGY.md` | Technical research notes |
| `tests/` | Numerical correctness checks |
| `results/` | Generated evidence and plots |

## Next steps

1. Validate semi-analytic prices against independent QuantLib references.
2. Expand seeds, quote noise models, initial quote coverage, and regimes.
3. Check Monte Carlo discretization separately from sampling uncertainty.
4. Construct nonlinear near-optimal calibration sets and extremize exotic values.
5. Evaluate target-oriented selection on a second exotic payoff and real,
   appropriately licensed European-style index option quotes.

No empirical market-data result is claimed at this stage.

The initial coupled refinement experiment is recorded in
[`results/convergence.csv`](results/convergence.csv). The 64-to-256-step
Asian price changes were about $0.006 and $0.021 across the two regimes;
these estimates have Monte Carlo error and the 256-step estimate is not
an exact solution.
