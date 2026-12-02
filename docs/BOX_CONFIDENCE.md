# Five-parameter outer confidence projection

Let the two observations have independent centered Gaussian errors
with known standard deviations and exact Heston means. The residual
sum of squares measured in noise units is chi-square with two degrees
of freedom at the true parameter. The 95% cutoff is exactly
`-2 log(0.05)`. The algorithm starts from a declared rectangular
parameter domain containing the truth under the model.

For each quote, take the distance from its observed value to the
outward-enclosed model-price interval on a box. The sum of the two
squared standardized distances lower-bounds the residual statistic
throughout that box. Discard only if the outward lower bound exceeds
the outward upper cutoff. Otherwise bisect the largest fractional
width relative to the original domain, prioritizing initial and
long-run variance on ties. If pricing fails, subdivide or retain
the unresolved box. At budget exhaustion, retain all unclassified
boxes. This gives an outer cover even when the budget is insufficient
to resolve a single rejection.

For the one-year variance target write
`w = theta + (v0 - theta) g(kappa)`, where
`g(k) = integral_0^1 exp(-ks) ds`. Since `0 < g < 1`,
the target grows in both variance coordinates. At each lower or upper
variance corner it is monotone in kappa because g decreases strictly.
Evaluating the two kappa endpoints at each corresponding variance
corner gives the lower and upper target bounds, rounded outward.
Project the union of remaining box intervals to an enclosing interval.

Coverage is conditional on the true parameter belonging to the
declared domain, the Gaussian observation model, and correct outward
enclosure by the current experimental interval backend. The
reproducible synthetic example uses two equal-count panels and fixed
noise offsets. It illustrates a finite-budget projection over one
local five-dimensional domain. It does not measure repeated-sample
coverage or produce a confidence interval for the SPX archive.

Both panels share the 0.4-year at-the-money call. The second call,
with strike-to-spot ratio 0.98, expires at 0.45 years in the short
panel and 1.5 years in the spread panel. Separate point interval
pricing checks give an upper residual sum of squares below 0.47
at the synthetic generating parameter in both panels. This supplies
a feasible point under the same interval-backend assumptions.
The command accepts `--boxes` to set the per-panel box budget.

| Nine evaluated boxes per panel | One-year variance outer interval | Rejected boxes | Unresolved boxes |
|---|---|---:|---:|
| Short panel | [0.04507073, 0.04602357] | 1 | 8 |
| Maturity-spread panel | [0.04507073, 0.04594165] | 3 | 4 |

The initial domain projected to [0.04507073, 0.04628261]. The
spread panel's reported outer interval was 8.6% narrower than the
short panel's under this budget. Both include the generating value
0.04522668. Every interval-pricing call completed. Widths include
computational slack from unresolved boxes, so their difference
is specific to this run and the chosen subdivision budget.
See [machine-readable results](../results/box_confidence_demo.json).

The [paired sweep](BOX_CONFIDENCE_SWEEP.md) repeats the comparison over six
settings and three fixed-tree budgets, including all ties and reversals.

```sh
OPENBLAS_NUM_THREADS=1 python -m research.box_confidence_demo /tmp/spx_box_confidence.json
```
