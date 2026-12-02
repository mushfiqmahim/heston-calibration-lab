# Inner and outer bounds on feasible variance width

This check uses the center of each of the two local parameter domains
from the [paired sweep](BOX_CONFIDENCE_SWEEP.md). Observations are the
refined Fourier prices at the center with zero noise offset. The
assumed quote noise scale remains 0.00003 and the feasible set uses
the same two-quote chi-square cutoff. The comparison concerns two
fixed synthetic panels per domain.

For each of the minimum and maximum endpoints, a constrained numerical
optimizer proposes a parameter point. Outward point-price intervals
must place the entire residual bound below the cutoff before the
point counts as a feasible witness. The optimizer's output alone
supplies no bound. Point-variance intervals give a lower bound on the
width by subtracting the upper bound of the low witness from the
lower bound of the high witness.

Each endpoint has its own priority queue ordered by the box's most
extreme possible one-year variance. A box is removed when the lower
bound on its standardized residual sum of squares exceeds the upper
cutoff. Every other box is split, or remains in the queue when the
budget runs out. Unavailable price bounds contribute zero to the
residual lower bound. The projected extreme includes the witness and
every surviving box. Subtracting the resulting lower and upper
endpoint bounds gives an upper bound on the feasible width. Report
all interval bounds conditional on the existing experimental interval
backend. A strict separation of the width brackets establishes an
ordering for the particular domain and observations.

## Results

Widths below are in one-year variance units. Each endpoint used
14 box evaluations. All eight points passed the feasibility
check, and all box-pricing calls returned enclosures.

| Center setting | Panel | Verified lower bound on width | Outer upper bound on width |
|---|---|---:|---:|
| Baseline | Short | 0.00054382 | 0.00095249 |
| Baseline | Spread | 0.00018156 | 0.00094061 |
| Higher initial variance | Short | 0.00048698 | 0.00098689 |
| Higher initial variance | Spread | 0.00021030 | 0.00098689 |

The decimal table rounds lower bounds down and upper bounds up.
Compared with the unrestricted domain widths, endpoint-directed
refinement cut the upper bounds by about 20% to 22%. The width
brackets overlap in both settings, so the comparison remains
undecided. The much smaller feasible span exhibited by the
spread witnesses suggests a candidate difference. The search
has left enough room beyond the spread witnesses that it cannot
certify an ordering at this budget. Further work can tighten the
spread endpoints through stronger joint quote bounds or a
larger subdivision budget before expanding the noise study.

The [machine-readable results](../results/box_confidence_endpoints.json)
include all feasible points, their interval residual upper bounds,
and box counts.

The [joint quote follow-up](BOX_CONFIDENCE_JOINT.md) combines both
prices to test box feasibility and tighten variance bounds directly.

```sh
OPENBLAS_NUM_THREADS=1 python -m research.box_confidence_endpoints /tmp/variance_endpoints.json --boxes 14
```
