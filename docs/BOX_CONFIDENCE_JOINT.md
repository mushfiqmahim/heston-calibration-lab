# Joint quote bounds for the variance endpoints

This follow-up keeps the observations, parameter domains, confidence
cutoff and verified feasible witnesses from the
[endpoint study](BOX_CONFIDENCE_ENDPOINTS.md).

Write the standardized two-quote residual as `r(p)` and the
one-year variance as `w(p)`. Each price uses its own fixed quadrature
mesh on a box. The implementation exports the midpoint quadrature
interval, an interval gradient of that quadrature, and a uniform bound
on the sum of the integration and tail errors. Both quotes use the same
exact decimal parameter midpoint. Apply the mean-value formula along
the segment from that midpoint to `p`, combining the two interval
gradient rows before multiplying by the common displacement.

For each chosen nonzero vector `a`, the resulting interval
`I_a` encloses `aᵀr(p)`. Therefore
`dist(0,I_a)² / ||a||₂²` is a lower bound
on the squared residual. Take the maximum over the directions and the
original independent-quote bound. Weight the two analytic error
allowances by the absolute coefficients before adding them.

The same construction encloses `w(p) − aᵀr(p)`. On the feasible
set, add `[−√c ||a||₂, √c ||a||₂]`, where
`c = −2 log(0.05)`. Intersect the result with the direct target
interval and inherit that bound in any child box. The numerical
least-squares weights propose directions. The outward interval
calculation determines their validity. This uses the same experimental
pricing enclosure backend as the earlier study.

## Fixed split results

The search uses the earlier split order. The short-only column gives
the previously verified lower bound on width, which is the comparison
threshold. Spread entries are outward upper bounds on width.

| Center setting | Short width lower bound | Earlier spread upper, 14 evaluations | Joint spread upper, 14 evaluations | Joint spread upper, 18 evaluations |
|---|---:|---:|---:|---:|
| Baseline | 0.00054382 | 0.00094061 | 0.00061600 | 0.00061442 |
| Higher initial variance | 0.00048698 | 0.00098689 | 0.00073630 | 0.00069881 |

At the matched budget the reductions in the spread outer bounds
were 34.5% and 25.4%. Both remained above the short witness thresholds
at 18 evaluations. Each of the four endpoint searches rejected two
boxes and completed without pricing errors. The
[full traces](../results/box_confidence_joint.json) show the endpoint
bound after each box evaluation.

```sh
OPENBLAS_NUM_THREADS=1 python -m research.box_confidence_endpoints /tmp/joint_spread.json --joint --panel spread --boxes 18 --workers 4
```

For adaptive splits, select the coordinate with the largest outward
contribution to the best joint target form. Every fifth split uses
the fixed order as a fallback. This changes which boxes are visited,
while the rejection and enclosure rules are identical.

## Adaptive split results

| Center setting | Verified short width lower bound | Adaptive spread width upper bound | Ordering established |
|---|---:|---:|---|
| Baseline | 0.00054382 | 0.00040328 | Spread is narrower |
| Higher initial variance | 0.00048698 | 0.00054013 | Unresolved |

At 24 boxes per endpoint, the baseline spread width upper bound
is strictly below the short width lower bound. Their ratio gives
a reduction of at least 25.8% within the declared baseline box at
these fixed observations. The higher-variance bounds still overlap.
This is a result for a specified synthetic scenario under the
interval backend assumptions. The
[adaptive traces](../results/box_confidence_joint_adaptive.json)
include the observed quotes and each endpoint update.

```sh
OPENBLAS_NUM_THREADS=1 python -m research.box_confidence_endpoints /tmp/joint_adaptive.json --joint --adaptive --panel spread --boxes 24 --workers 4
```
