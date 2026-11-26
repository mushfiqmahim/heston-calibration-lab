"""Reuse one outward price cache across paired Gaussian noise draws."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
import json
from pathlib import Path

from mpmath import iv
import numpy as np

from hestonlab.box_confidence import target_bounds
from hestonlab.interval_pricing import interval_call, real
from hestonlab.pricing import heston_calls, variance_swap
from research.box_confidence_demo import BOX, MARKET, SIGMA


DOMAINS = {"baseline": BOX, "higher_initial_variance": (
    (.0594, .0606), (1.196, 1.204), (.0394, .0406),
    (.349, .351), (-.452, -.448))}
SPECS = ((1., .4), (.98, .45), (.98, 1.5))
BUDGETS = (1, 7, 15)
SPLIT_ORDER = (0, 2, 1, 3)


def tree(bounds):
    cells = [tuple(tuple(Decimal(str(x)) for x in pair) for pair in bounds)]
    for i in range((max(BUDGETS) + 1) // 2 - 1):
        cell = cells[i]
        axis = SPLIT_ORDER[(i + 1).bit_length() - 1]
        a, b = cell[axis]
        mid = (a + b) / 2
        cells.extend(cell[:axis] + (pair,) + cell[axis + 1:] for pair in ((a, mid), (mid, b)))
    return cells


def price_cell(job):
    name, i, cell = job
    intervals = []
    for k, t in SPECS:
        try:
            p = interval_call(MARKET, k, t, cell, tolerance=SIGMA, centered=True)
            intervals.append((p["lower"], p["upper"]))
        except (ArithmeticError, ValueError):
            intervals.append(None)
    return name, i, intervals


def project(targets, prices, ys, ids, budget):
    cutoff = (-2 * iv.ln(real(".05"))).b
    retained = []
    stack = [0]
    while stack:
        i = stack.pop()
        distance = iv.mpf(0)
        for j in ids:
            bounds = prices[i][j]
            if bounds is None:
                continue
            lo, hi = map(iv.mpf, bounds)
            y = real(ys[j])
            gap = max((lo-y).a, (y-hi).a, iv.mpf(0))
            distance += (gap / real(SIGMA))**2
        if distance.a > cutoff:
            continue
        if 2*i + 2 < budget:
            stack.extend((2*i + 1, 2*i + 2))
        else:
            retained.append(targets[i])
    return ((min(x[0] for x in retained), max(x[1] for x in retained))
            if retained else None)


def measure(cells, prices, noise, bounds):
    targets = [target_bounds(cell) for cell in cells]
    results = []
    for fraction in (.125, .5, .875):
        truth = np.array([a + fraction*(b-a) for a, b in bounds])
        true_w = float(variance_swap(truth))
        means = np.array([heston_calls(MARKET, k, t, truth, 640, 720) for k, t in SPECS])
        offsets = noise[:, [0, 1, 1]]
        runs = {b: [] for b in BUDGETS}
        for y in means + SIGMA*offsets:
            previous = [targets[0], targets[0]]
            for budget in BUDGETS:
                pair = [project(targets, prices, y, ids, budget) for ids in ((0, 1), (0, 2))]
                for old, new in zip(previous, pair):
                    assert new is None or (old is not None and old[0] <= new[0] <= new[1] <= old[1])
                previous = pair
                runs[budget].append(pair)
        aggregate = {}
        for budget, pairs in runs.items():
            both = [pair for pair in pairs if all(x is not None for x in pair)]
            widths = np.array([[hi-lo for lo, hi in pair] for pair in both])
            diffs = widths[:, 0] - widths[:, 1] if len(widths) else np.array([])
            contains = [sum(pair[j] is not None and pair[j][0] <= true_w <= pair[j][1]
                            for pair in pairs) for j in range(2)]
            aggregate[budget] = dict(draws=len(pairs), both_nonempty=len(both),
                                     contains_truth=contains,
                                     empty=[sum(pair[j] is None for pair in pairs) for j in range(2)],
                                     mean_width_both=widths.mean(axis=0).tolist() if len(widths) else None,
                                     spread_narrower=int(sum(diffs > 1e-14)),
                                     short_narrower=int(sum(diffs < -1e-14)),
                                     tied=int(sum(abs(diffs) <= 1e-14)))
        results.append(dict(fraction=fraction, truth=truth.tolist(), target=true_w, budgets=aggregate))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    trees = {name: tree(bounds) for name, bounds in DOMAINS.items()}
    jobs = [(name, i, cell) for name, cells in trees.items() for i, cell in enumerate(cells)]
    cache = {name: {} for name in trees}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for name, i, intervals in pool.map(price_cell, jobs):
            cache[name][i] = intervals
            print(name, i + 1, len(trees[name]), flush=True)
    noises = np.random.default_rng(20261126).standard_normal((len(trees), 256, 2))
    result = dict(seed=20261126, sigma=SIGMA, specs=SPECS, budgets=BUDGETS, domains={})
    for (name, cells), noise in zip(trees.items(), noises):
        result["domains"][name] = dict(bounds=DOMAINS[name],
            unavailable=sum(x is None for cell in cache[name].values() for x in cell),
            scenarios=measure(cells, cache[name], noise, DOMAINS[name]))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
