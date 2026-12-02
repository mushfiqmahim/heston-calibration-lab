"""Budgeted outer confidence projection for independent Gaussian quotes."""
from dataclasses import dataclass
from decimal import Decimal
from heapq import heappop, heappush
from itertools import count

from mpmath import iv

from .interval_pricing import _endpoints, interval_call, real


@dataclass(frozen=True)
class Quote:
    """One observed call quote with its maturity, strike and noise standard deviation."""
    strike: float
    maturity: float
    observed: float
    sigma: float


def target_bounds(box):
    """Enclose one-year expected variance using exact corner monotonicity."""
    v, k, theta, _, _ = box
    # w=theta+(v-theta)g(k), g strictly decreasing and in (0,1).
    # w increases in v and theta, and is monotone in k at each corner.
    lower = [real(theta[0]) + (real(v[0]) - real(theta[0])) *
             (1 - iv.exp(-real(x))) / real(x) for x in k]
    upper = [real(theta[1]) + (real(v[1]) - real(theta[1])) *
             (1 - iv.exp(-real(x))) / real(x) for x in k]
    return min(_endpoints(x)[0] for x in lower), max(_endpoints(x)[1] for x in upper)


def confidence_projection(market, box, quotes, evaluations, tolerance=.002,
                          enclose=interval_call):
    """95% chi-square projection for two quotes, conditional on the pricer.

    Retain every unclassified box, including pricing failures. The algorithm
    divides the supplied decimal box, never expanding the claimed domain.
    """
    if len(quotes) != 2 or any(q.sigma <= 0 for q in quotes) or evaluations < 0:
        raise ValueError("Supply two quotes with positive noise and a nonnegative budget")
    box = tuple(tuple(Decimal(str(x)) for x in pair) for pair in box)
    if len(box) != 5 or any(a > b for a, b in box) or box[1][0] <= 0:
        raise ValueError("Supply five ordered intervals with positive kappa")
    threshold = -2 * iv.ln(real(".05"))
    serial = count()
    queue = []
    terminal = []
    used = rejected = unavailable = 0
    initial_bounds = target_bounds(box)

    def push(cell):
        lower, upper = target_bounds(cell)
        heappush(queue, (-(upper - lower), next(serial), lower, upper, cell))

    push(box)
    while queue and used < evaluations:
        _, _, lower, upper, cell = heappop(queue)
        distance = iv.mpf(0)
        used += 1
        try:
            for quote in quotes:
                price = enclose(market, quote.strike, quote.maturity, cell,
                                tolerance=tolerance, centered=True)
                # Binary64 bounds are interpreted as exact and were exported outward.
                left, right = iv.mpf(price["lower"]), iv.mpf(price["upper"])
                y = real(quote.observed)
                gap = max((left - y).a, (y - right).a, iv.mpf(0))
                distance += (gap / real(quote.sigma))**2
                if distance.a > threshold.b:
                    break
        except (ValueError, ArithmeticError):
            unavailable += 1
        if distance.a > threshold.b:
            rejected += 1
            continue
        widths = [(b - a) / (initial_b - initial_a) if initial_a != initial_b else 0
                  for (a, b), (initial_a, initial_b) in zip(cell, box)]
        # For equally refined dimensions prioritize direct target coordinates.
        axis = max((0, 2, 1, 3, 4), key=widths.__getitem__)
        a, b = cell[axis]
        middle = (a + b) / 2
        if not a < middle < b:
            terminal.append((lower, upper))
            continue
        push(cell[:axis] + ((a, middle),) + cell[axis + 1:])
        push(cell[:axis] + ((middle, b),) + cell[axis + 1:])
    remaining = terminal + [(lower, upper) for _, _, lower, upper, _ in queue]
    projection = ((min(x[0] for x in remaining), max(x[1] for x in remaining))
                  if remaining else None)
    return dict(initial=initial_bounds, projection=projection, evaluated=used,
                rejected=rejected, unresolved=len(remaining), pricing_failures=unavailable)
