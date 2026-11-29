"""Bracket variance range widths with feasible points and endpoint searches."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from heapq import heappop, heappush
from itertools import count
import json
from pathlib import Path

from mpmath import iv
import numpy as np
from scipy.optimize import minimize

from hestonlab.box_confidence import target_bounds
from hestonlab.interval_pricing import _endpoints, interval_call, real
from hestonlab.pricing import heston_calls, variance_swap
from research.box_confidence_sweep import DOMAINS, MARKET, SIGMA, SPECS


def residual(parameters, contracts, observed, centered, tolerance):
    """Enclose a boxwise residual lower bound and a uniform upper bound."""
    lower = iv.mpf(0)
    upper = iv.mpf(0)
    failures = 0
    for (k, t), y in zip(contracts, observed):
        try:
            r = interval_call(MARKET, k, t, parameters, tolerance=tolerance,
                              centered=centered)
        except (ArithmeticError, ValueError):
            failures += 1
            continue
        lo, hi = iv.mpf(r["lower"]), iv.mpf(r["upper"])
        obs = real(y)
        gap = max((lo - obs).a, (obs - hi).a, iv.mpf(0))
        lower += (gap / real(SIGMA))**2
        upper += (abs(iv.mpf([lo, hi]) - obs) / real(SIGMA))**2
    return lower.a, upper.b, failures


def witness(bounds, contracts, observed, sign, cutoff):
    lo, hi = np.array(bounds).T
    def point(x):
        return lo + np.clip(x, 0, 1)*(hi-lo)
    def constraint(x):
        prices = np.array([heston_calls(MARKET, k, t, point(x), 160, 360)
                           for k, t in contracts])
        return 5.6 - np.sum(((prices - observed)/SIGMA)**2)
    fit = minimize(lambda x: sign*1e4*variance_swap(point(x)), np.full(5, .5),
                   method="SLSQP", bounds=[(0, 1)]*5,
                   constraints=[{"type": "ineq", "fun": constraint}],
                   options={"ftol": 1e-10, "maxiter": 120})
    # Slightly retract toward the generating point if certification is inconclusive.
    for factor in (1., .98, .9, 0.):
        candidate = point(.5 + factor*(fit.x - .5))
        # Decimal clamping protects exact domain membership at binary64 endpoints.
        p = tuple(min(max(Decimal(str(x)), Decimal(str(a))), Decimal(str(b)))
                  for x, (a, b) in zip(candidate, bounds))
        _, upper, failures = residual(p, contracts, observed, False, 8e-7)
        if not failures and upper <= cutoff.a:
            return dict(point=list(map(str, p)), target=target_bounds([(x, x) for x in p]),
                        residual_upper=_endpoints(upper)[1])
    raise ArithmeticError("No feasible witness verified")


def search(job):
    name, panel, sign, budget = job
    bounds = DOMAINS[name]
    box = tuple(tuple(Decimal(str(x)) for x in pair) for pair in bounds)
    contracts = (SPECS[0], SPECS[1 if panel == "short" else 2])
    truth = np.mean(bounds, axis=1)
    observed = [float(heston_calls(MARKET, k, t, truth, 640, 720)) for k, t in contracts]
    cutoff = -2 * iv.ln(real(".05"))
    verified = witness(bounds, contracts, observed, sign, cutoff)
    incumbent = verified["target"][1] if sign == 1 else -verified["target"][0]
    queue, serial = [], count()
    checked = rejected = failures = 0

    def push(cell, depth):
        a, b = target_bounds(cell)
        edge = a if sign == 1 else -b
        heappush(queue, (edge, next(serial), depth, cell))

    push(box, 0)
    for _ in range(budget):
        if not queue or queue[0][0] >= incumbent:
            break
        edge, _, depth, cell = heappop(queue)
        lower, _, missing = residual(cell, contracts, observed, True, SIGMA)
        checked += 1
        failures += missing
        if lower > cutoff.b:
            rejected += 1
            continue
        axis = (0, 2, 0, 2, 1, 3, 4)[depth % 7]
        a, b = cell[axis]
        m = (a+b)/2
        if not a < m < b:
            heappush(queue, (edge, next(serial), depth, cell))
            break
        for pair in ((a, m), (m, b)):
            push(cell[:axis] + (pair,) + cell[axis+1:], depth+1)
    outer = min(incumbent, queue[0][0]) if queue else incumbent
    return name, panel, "min" if sign == 1 else "max", dict(
        witness=verified, outer=sign*outer, checked=checked, rejected=rejected,
        pricing_failures=failures, contracts=contracts, observed=observed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--boxes", type=int, default=14)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if args.boxes < 0:
        parser.error("--boxes must be nonnegative")
    jobs = [(name, panel, sign, args.boxes) for name in DOMAINS
            for panel in ("short", "spread") for sign in (1, -1)]
    result = {name: {p: {} for p in ("short", "spread")} for name in DOMAINS}
    with ProcessPoolExecutor(max_workers=args.workers) as workers:
        for name, panel, end, record in workers.map(search, jobs):
            result[name][panel][end] = record
            print(name, panel, end, record["outer"], record["witness"]["target"], flush=True)
    for panels in result.values():
        for ends in panels.values():
            lo, hi = ends["min"], ends["max"]
            inner = iv.mpf(hi["witness"]["target"][0]) - iv.mpf(lo["witness"]["target"][1])
            outer = iv.mpf(hi["outer"]) - iv.mpf(lo["outer"])
            ends["width_bounds"] = [max(0., _endpoints(inner)[0]), _endpoints(outer)[1]]
    args.output.write_text(json.dumps(dict(box_budget_per_endpoint=args.boxes, domains=DOMAINS,
                                          sigma=SIGMA, results=result), indent=2) + "\n")


if __name__ == "__main__":
    main()
