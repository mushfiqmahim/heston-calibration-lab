# Research log

This is the full running record of experiments, in the order they were done. For a short overview, see the [main README](../README.md).

## Beyond calibration: Heston pricing uncertainty

The [2022 SPX pilot](SPX_2022_RESULTS.md) applies a development-locked, equal-count comparison to the HistoricalData.net sample. On 84 September–December sessions, the mean daily SPX AM holdout midpoint RMSE was 8.07 index points for short-only calibration and 2.07 with training spread across maturities. See the [protocol](SPX_2022_PROTOCOL.md) for shared forward inputs, market data limitations, and reproduction commands.

The [whole-expiry follow-up](SPX_EXPIRY_FOLLOWUP.md) withholds entire maturities from both 48-quote fits. On the same 84 later dates, with forwards estimated solely from other expiries, maturity spreading reduced daily mean RMSE from 7.66 to 1.87 at the interior target and from 19.07 to 6.42 at the longest eligible expiry.

## Official market-data demonstration and interval certification

The [Cboe validation note](CBOE_VALIDATION.md) reports the
first actual option-chain experiments on two official demonstration
samples (January 4, 2016 and August 25, 2023). After filtering there
were 1,516 usable European SPX contracts, including 378 held-out
quotes. At the same quote budget, spreading training contracts
across maturities reduced mean held-out pricing RMSE from 5.2391
to 1.1541 index points in 2016 and from 5.2565 to 2.0574 in 2023.
These two dates are demonstrations, not a representative market panel.

The [interval certification note](INTERVAL_CERTIFICATION.md)
combines interval arithmetic for the half-shift characteristic
function with analytic tail and quadrature bounds. It also handles
supported five-parameter boxes. Fixed-parameter test prices were
enclosed at micro-dollar width, and four market-derived test prices
at under 0.0023 index-point width. The arithmetic backend remains
experimental, and direct parameter-box intervals are too wide for
practical global confidence regions without further refinement.

The centered interval extension computes five simultaneous interval
gradients and intersects the mean-value and direct quadrature enclosures.
Across seven supported synthetic boxes, widths decrease by 10.24–84.83×
and all 560 sampled prices remain enclosed. Run
`python -m research.centered_interval_check` to reproduce this experiment.
These are local price enclosures, not a completed global confidence set.

## Coverage-aware calibration uncertainty

[Confidence-set note](CONFIDENCE.md) separates confidence regions
with finite-sample coverage under known Gaussian quote covariance from
numerical optimizer witness ranges. Exact rank-calibrated finite-library
tests work when the truth belongs to the library but fail badly off-grid.
A continuous one-parameter matched-drift confidence cover uses a new
linear price modulus derived by stopped Girsanov relative entropy and
a dual-norm cell rejection criterion.

On 1,200 fresh non-grid synthetic observations with mixed maturities,
the 4,096-cell directional cover achieved 98.92% observed coverage
and mean nonempty variance interval width 0.002703. The true mathematical
coverage guarantee requires exact anchor prices or verified numerical
error enclosures, not merely numerical quadrature refinement.

The [internal proof audit](PROOF_AUDIT.md) records assumptions
and outstanding checks. A separate numerical experiment demonstrates
the effect of correlated quote noise on the earlier independent-noise
design objective.

A joint-drift extension covers two unknown coordinates, but produced
near-vacuous intervals at the tested grid resolution. The
[Fourier error note](FOURIER_ERROR.md) derives analytic tail
and Simpson discretization bounds. Four test prices had error budgets
below $0.000004 and refinement disagreement below $0.000000009;
certified floating-point nodal evaluation remains open.

## Sharp separation theorem

[Sharp-rate proof](SHARP_RATE.md) strengthens the earlier
matched-drift result: the maximum near-money vanilla quote gap for a
fixed matched-drift Heston pair is of order T^2 for nonzero correlation
and T^(5/2) for zero correlation. Both upper and lower order bounds are
derived, using a scaled Riccati expansion, stopped moment estimates,
Fourier domination and static replication. In the ideal two-model
Gaussian experiment the corresponding oracle separation thresholds are
n*T^4 and n*T^5. Numerical log-log slopes are 2.005 and 2.497.
These working derivations still require independent review and a
comprehensive mathematical priority search.

![Sharp separation rates](../results/sharp_rate.png)

## Nonlocal target-aware quote selection

[Pair-design note](PAIR_DESIGN.md) develops finite-library
maximin and worst-binary-risk optimization as mixed-integer linear
programs. An eight-contract finite optimum attains minimum pair
information 143.66 versus 35.08 for a uniform grid. However, when all
five parameters are calibrated continuously on held-out models, the
original maximin policy performs worse than D-optimal selection.
A separate exploratory extended-library, maturity-coverage policy
improves upon the original maximin but still trails D-optimal
selection in target RMSE. Both the success and negative transfer
are reported.

[Working manuscript plan](PAPER_PLAN.md)

[Research manuscript draft](MANUSCRIPT.md) consolidates the
mathematical results, proofs, statistical assumptions and empirical
limitations. The [prior-art assessment](LITERATURE_REVIEW.md)
identifies the closest established results and unresolved priority
questions. The [multi-year empirical protocol](EMPIRICAL_PROTOCOL.md)
specifies the next study before licensed data are acquired.

## Mathematical results: exact identification versus noisy inference

The [theory note](THEORY.md) derives five propositions. In
particular, two models with equal initial variance, volatility diffusion
and initial variance drift have vanilla price differences of order
O(T^2) as maturity T tends to zero, uniformly on bounded strike sets.
For independent Gaussian quote noise bounded away from zero, a fixed
long-horizon variance target remains non-identifiable in minimax risk
when n times the fourth power of the maximum observed maturity tends
to zero. Conversely, an exact continuum of calls for maturities near
zero identifies all five parameters from the first four maturity
derivatives of the characteristic log transform (including degenerate
drift and correlation cases).

In the explicit matched-drift example, nine one-day options have a
maximum numerical price gap of about $0.00001578. Yet the one-year
variance strikes differ by 0.00712434 (volatility equivalents 22.97%
and 21.37%). The analytic two-point risk lower bound under $0.10 quote
noise is 0.00350134 annualized variance units. See the precise
assumptions, proofs, numerical checks and limits in the theory note.

![Short-maturity identification](../results/short_maturity.png)

## Model misspecification

60 additional fits compare ordinary Heston calibration to synthetic
Heston-plus-jump quotes. Full-panel expected log-quadratic-variation
RMSE increases from 0.000331 without jumps to 0.005970 at a jump
intensity of 1.5 per year. The associated vanilla holdout RMSE increases
from $0.01375 to $0.06851. Expected log-QV and the log-contract functional
are distinct in the jump model and reported independently.
See [findings](FINDINGS.md) and
[`results/misspecification/summary.json`](../results/misspecification/summary.json).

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
| Target-oriented (c-optimal) | 0.04157 |
| D-optimal | 0.04506 |
| Near-ATM | 0.04735 |

All 240 final numerical fits reported convergence. The target-oriented
method did **not** beat the uniform grid in this experiment. A paired
stratified bootstrap of its RMSE difference versus the uniform grid gave
the descriptive 95% percentile interval [-0.00317, 0.01689] dollars.
(Regenerated in December 2026 with the current pricing and calibration code;
the first version reported c-optimal RMSE $0.04127 and interval
[-0.00571, 0.01777]. The other four methods were unchanged to five decimals.)
These results motivate studying robustness to weakly identified pilot
calibrations rather than assuming target-specific selection always wins.

![Quote selection benchmark](../results/quote_selection.png)

## Fresh fixed-protocol replication

The follow-up uses 30 independent quote-noise panels per budget, three
generating regimes, two noise levels and six selection policies. All 360
final fits reported convergence. A disjoint vanilla grid is now shared
by every policy.

| Policy | Asian RMSE, 12 quotes | Asian RMSE, 18 quotes | Barrier RMSE, 18 quotes |
|---|---:|---:|---:|
| Random | 0.02762 | 0.02616 | 0.02371 |
| Near-ATM | 0.04454 | 0.02656 | 0.02697 |
| Uniform | 0.03374 | 0.02442 | 0.01820 |
| D-optimal | 0.03210 | 0.02922 | 0.01805 |
| c-optimal | 0.03812 | 0.03594 | 0.05132 |
| Ensemble | 0.03749 | 0.03169 | 0.01535 |

An ensemble did not outperform random or uniform selection consistently
for its intended Asian target. It showed the lowest sampled barrier RMSE
at 18 quotes, but that is a secondary, exploratory outcome—not a claim of
statistically established barrier superiority. At the 18-quote budget,
uniform outperformed the ensemble on Asian valuation, with a descriptive
paired bootstrap interval for the ensemble-minus-uniform RMSE difference
of [$0.00141, $0.01245].

![Fresh replication](../results/confirmatory/benchmark.png)

### Independent pricing verification

The original analytic transform/two-probability inversion was compared
with a numerical Riccati ODE solver and Lewis half-shift inversion on 176
contracts (four regimes, four maturities, eleven strikes, nonzero dividends).
The maximum absolute disagreement was $0.00000262. This is a separate
implementation check, not a QuantLib check or a global error bound.

A separate 60-parameter stress scan found default-versus-refined
quadrature discrepancies up to $0.0090 at three months and $0.0144 at
0.05 years. The market-data fitter therefore uses refined quadrature and
reports an additional refinement check; the original experiments retain
their original settings for reproducibility.

### Calibration risk beyond a one-dimensional profile

For the one synthetic snapshot in the profile study, deterministic
constrained optimization found two parameter sets consistent with the
sparse-panel loss threshold that imply one-year variance-swap strikes
of 0.039569 and 0.081348 (volatility equivalents 19.89% and 28.52%).
With all 44 quotes, corresponding feasible witnesses were 0.043846 and
0.046027 (20.94% and 21.45%). The observed variance-strike width narrowed
by about 94.8%. Refined quadrature verified feasibility of all four
witnesses. These are numerical feasible witnesses for one snapshot,
not certified global ranges or formal confidence intervals.

### Exploratory follow-up

A four-scenario ensemble method was evaluated on a separate seed (16 trials
per method). Its Asian valuation RMSE was $0.04650 versus $0.06683 for
single-pilot c-optimal selection, an observed reduction of about 30.4%.
Random selection remained better ($0.03848); the uniform grid was $0.05024.
This small, post-pilot experiment is not confirmatory evidence of superiority.
See [follow-up results](../results/ensemble_followup/summary.json).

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
python -m research.reference_check
python -m research.quadrature_stress
python -m research.short_maturity
python -m research.plot_theory
python -m research.model_misspecification
python -m research.sharp_rate
python -m research.plot_sharp_rate
python -m research.pair_design
python -m research.pair_risk_design
python -m research.pair_design_continuous
python -m research.coverage_design
python -m research.confidence_study
python -m research.continuous_confidence
python -m research.continuous_confidence --cells 4096 --suffix _fine
python -m research.correlated_design
python -m research.audit_sharp_rate
python -m research.joint_drift_confidence
python -m research.enclosed_fourier_check
python -m research.interval_pricing_check
python -m research.interval_parameter_boxes
python -m research.confirmatory
python -m research.plot_confirmatory
python -m research.nonlinear_extrema
python -m research.variance_extrema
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

See [methodology](METHODOLOGY.md) for model, derivation, limitations,
and the planned replication. [Pilot results](../results/pilot/summary.json) report
actual executed simulation results, not market returns.

## Initial calibration-risk finding

In one controlled synthetic quote snapshot, a profile over mean reversion
accepted all 36 sampled sparse-panel points under a descriptive loss-increase
threshold of 3.84. With 44 quotes, the accepted profile narrowed to 7 points.
The sampled Asian price range narrowed from about $0.078 to $0.016, while
the sampled down-and-out put range narrowed from about $0.139 to $0.025.
These are observed ranges for a one-dimensional profile, not certified global
pricing bounds or confidence intervals.

![Calibration profile](../results/profile.png)

## Repository structure

| Path | Purpose |
|---|---|
| `hestonlab/pricing.py` | European and Asian pricing; Black–Scholes benchmark |
| `hestonlab/calibration.py` | Multistart fitting, sensitivities and design |
| `research/run_experiment.py` | Reproducible synthetic benchmark |
| `research/profile_calibration.py` | Profile-loss experiment |
| `research/barrier_profile.py` | Second path-dependent payoff comparison |
| `research/confirmatory.py` | Frozen-design fresh replication |
| `hestonlab/reference.py` | Alternative Riccati ODE/Fourier pricing |
| `hestonlab/market_data.py` | European quote normalization and holdout fitting |
| `docs/METHODOLOGY.md` | Technical research notes |
| `tests/` | Numerical correctness checks |
| `results/` | Generated evidence and plots |

## Next steps

1. Validate semi-analytic prices against independent QuantLib references.
2. Expand seeds, quote noise models, initial quote coverage, and regimes.
3. Check Monte Carlo discretization separately from sampling uncertainty.
4. Construct nonlinear near-optimal calibration sets and extremize exotic values.
5. Expand the two-date empirical demonstration to a representative licensed
   European-style index option panel, and cross-check the interval backend.

## Market-data replication

The quote importer is ready for a licensed synchronous European option
snapshot. See [market-data protocol](MARKET_DATA.md) for required
columns, filtering, train-only put-call parity estimates and data limitations.

The initial coupled refinement experiment is recorded in
[`results/convergence.csv`](../results/convergence.csv). The 64-to-256-step
Asian price changes were about $0.006 and $0.021 across the two regimes;
these estimates have Monte Carlo error and the 256-step estimate is not
an exact solution.
