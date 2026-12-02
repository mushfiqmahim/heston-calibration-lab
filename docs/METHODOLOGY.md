# Methodology and research protocol

## Model

Under the risk-neutral measure, with constant rate r and dividend yield q:

    dS = (r-q)S dt + sqrt(v) S dW1
    dv = kappa(theta-v) dt + xi sqrt(v) dW2
    d<W1,W2> = rho dt

Parameters are v0, kappa, theta, xi, rho. Positive variance parameters and
correlation strictly between -1 and 1 are enforced by bounded optimization.
The Feller inequality is not imposed: a square-root variance process may
reach zero without being mathematically invalid. The numerical Euler scheme
requires separate convergence checks, particularly near zero.

The calibration loss is the sum of squared quote residuals standardized by
their known synthetic noise standard deviation. Normalized coordinates map
the parameter box to [0,1]^5; finite-difference derivatives refer to these
coordinates. Bounds are research choices, not universal market restrictions.

## Local goal-oriented selection

Let J be the matrix of weighted vanilla price gradients, and g the gradient
of the discounted arithmetic Asian price at the pilot calibration. Define
M = J'J + lambda I, with a small positive ridge to stabilize ill-conditioning.
The local linearized target variance proxy is g'M^(-1)g. This is not a
nonlinear confidence guarantee; it assumes a locally accurate model and
independent homoskedastic standardized residuals.

Adding candidate weighted gradient a changes M to M + aa'. Applying the
Sherman–Morrison identity gives the reduction in the variance proxy:

    delta = (g'M^(-1)a)^2 / (1 + a'M^(-1)a).

Select the candidate with maximal delta and repeat until the quote budget
is exhausted. D-optimal selection instead maximizes the log determinant
increment log(1 + a'M^(-1)a), encouraging broad parameter identification.
Neither greedy policy is established here as globally optimal.

### Exploratory ensemble follow-up

Weak pilot identification can undermine the single local linearization.
After observing the first experiments, we defined a separate exploratory
policy: fit three independently perturbed initial quote panels in addition
to the original pilot; compute a local information matrix and target gradient
at each fit; and choose the next quote by averaging fractional variance
reductions across scenarios. This is a heuristic uncertainty ensemble,
not a posterior sample. A separate seed is used for follow-up evaluation.
Comparisons are exploratory, not confirmatory, because the method was
designed after inspecting the baseline results.

## Synthetic experiment

* Spot 100, continuously compounded risk-free rate 3%, dividend yield zero.
* 44 European call candidates: strikes 75 through 125 in increments of 5;
  expiries 0.25, 0.5, 1 and 2 years.
* Six common initial observations: strikes 95, 100, 105 at the two short
  maturities. Each policy selects six more quotes.
* Two predetermined generating parameter vectors (moderate and high volatility)
  and two independent Gaussian quote noise levels ($0.05 and $0.15).
* One-year arithmetic Asian call, strike 100, 64 evenly spaced observations.
  Target valuation uses full-truncation Euler and common random draws;
  design draws and evaluation draws are independent. Errors against synthetic
  truth use paired payoffs to reduce sampling variance.
* Target selection observes the common initial noisy quotes, not other
  candidate quotes or the true generating parameters. It uses a fixed local
  linearization of the initial fit rather than sequential re-estimation.
* Evaluation fits each selected noisy subset, compares against synthetic
  truth, and reports RMSE on unselected clean vanilla quotes. That holdout
  differs by method, so it is descriptive, not a perfectly common test set.

## Limitations and checks

Gaussian synthetic perturbations can violate static no-arbitrage constraints;
this is an intentional measurement-error model, not an exchange simulator.
Generating and fitting the same model isolates calibration uncertainty, but
does not test misspecification risk. The target truth is a numerical estimate
under the same discretized dynamics; it does not establish continuous-time
Asian pricing accuracy. Paired Monte Carlo SEs do not encompass the parameter
or time-discretization error. The ridge can materially affect sparse-design
results; test sensitivity. Small pilots provide descriptive evidence only.
No inference about trading profitability or real-world outperformance follows.

## Nonlinear mean-reversion profile

For one separately seeded synthetic snapshot with $0.10 quote noise, compare
the six initial contracts with all 44 candidates. Fix kappa on a 35-point
grid, add the fitted kappa, and re-optimize the four remaining coordinates
from two starts. Retain sampled points with loss increase <= 3.84 relative
to the best unrestricted numerical fit. This threshold is a conventional
one-degree-of-freedom likelihood-ratio reference, used descriptively: sparse
data and parameters at boundaries invalidate a routine asymptotic coverage
claim. Reprice the Asian call and a discretely monitored down-and-out put
(strike 100, barrier 85, expiry one year, 64 monitoring dates) across these
profile points. Report the observed ranges and paired Monte Carlo error;
these do not exhaust the full five-dimensional near-optimal set. The
barrier payoff is discontinuous, which makes accurate path simulation and
sensitivity estimation particularly important.

## Related research

* Heston (1993), [A Closed-Form Solution for Options with Stochastic Volatility](https://doi.org/10.1093/rfs/6.2.327).
* Detlefsen and Härdle (2006), [Calibration Risk for Exotic Options](https://doi.org/10.18452/3928).
* Deryabin (2007), [On Bounds for Model Calibration Uncertainty](https://www.risk.net/journal-risk-model-validation/2164387/bounds-model-calibration-uncertainty).
* Cui, del Baño Rollin and Germano (2017), [Full and Fast Calibration of the Heston Stochastic Volatility Model](https://eprints.lse.ac.uk/83754/).
* Pfante and Bertschinger (2016), [Uncertainty Estimates in the Heston Model via Fisher Information](https://arxiv.org/abs/1610.04760).
* Attia, Alexanderian and Saibaba (2018), [Goal-Oriented Optimal Design of Experiments for Large-Scale Bayesian Linear Inverse Problems](https://arxiv.org/abs/1802.06517).

The proposed contribution is an application and controlled benchmark of
goal-oriented quote selection, not a claim that the selection criterion,
calibration risk, or Heston parameter uncertainty is new.
