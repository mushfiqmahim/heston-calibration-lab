# Paired synthetic confidence projection sweep

The original nine-box experiment used a single truth and fixed noise
offsets. This follow-up compares two maturity allocations over two
declared local five-dimensional domains. The second domain starts from
higher initial variance and lower long-run variance, mean reversion,
vol-of-vol, and absolute correlation. Each domain has three generating
parameters at fractions 0.125, 0.5, and 0.875 along its diagonal.

For each domain generate 256 independent two-coordinate standard-normal
draws using seed 20261126. Reuse the draws across its three settings
and pair the same standardized noise across both maturity allocations
at each setting. The shared call expires at 0.4 years and has strike 1.
The second has strike 0.98 and expires at 0.45 or 1.5 years. All noise
standard deviations are 0.00003 in normalized price units. Simulated
means use the refined Fourier pricer.

This sweep uses a fixed tree to reuse outward price intervals. The
first three splits bisect initial variance, long-run variance, and
mean reversion in order. Each box still allows all five coordinates
to vary. The budgets are the complete tree prefixes of 1, 7, and 15
nodes, with fewer per-draw visits when an ancestor is rejected. These
budgets differ from the adaptive priority queue in the original
experiment. An unavailable price contributes zero to a conservative
residual lower bound. The projection retains every leaf of the
remaining tree. A runtime assertion checks that increasing the
budget never expands an interval.

Report truth containment, empty projections, and paired widths on
draws where both projections are nonempty. Compare maturity coverage
within each setting and budget. Rates are descriptive for the six
specified conditions and one noise scale. Interval validity depends
on the experimental arithmetic backend and the declared domain.

## Results

| Box budget per panel | Spread narrower | Tied | Short narrower | Reduction in pooled mean width |
|---:|---:|---:|---:|---:|
| 1 | 0 | 1,536 | 0 | 0.0% |
| 7 | 162 | 1,374 | 0 | 2.3% |
| 15 | 581 | 953 | 2 | 4.0% |

At 15 boxes, mean width fell by 6.2%–6.9% in the four near-corner
settings. Both center settings retained the full initial variance
range under every budget and every draw. Each reported projection
contained its generating value, and there were zero empty intervals
or pricing failures. This observed containment reflects conservative
outer bounds in these local boxes. The sweep cannot establish
nominal coverage or distinguish tight feasible sets from slack
left by the finite tree. The largest change in a simulated true
price when increasing from 640 to 960 quadrature nodes and from
cutoff 720 to 960 was 5.6e-14 in normalized price units.

[Full per-setting aggregates](../results/box_confidence_sweep.json)

The [endpoint study](BOX_CONFIDENCE_ENDPOINTS.md) checks the two center
settings with outward-verified feasible points and searches directed
at the minimum and maximum variance separately.

```sh
OPENBLAS_NUM_THREADS=1 python -m research.box_confidence_sweep /tmp/box_confidence_sweep.json --workers 8
```
