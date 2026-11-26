"""Compare two equal-count synthetic quote panels over a declared local box."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from hestonlab.box_confidence import Quote, confidence_projection
from hestonlab.pricing import Market, heston_calls, variance_swap


MARKET = Market(spot=1, rate=0, dividend=0)
BOX = ((.0394, .0406), (1.996, 2.004), (.0494, .0506),
       (.449, .451), (-.652, -.648))
TRUTH = (.03955, 2., .04955, .45, -.65)
SIGMA = .00003
NOISE_Z = (.15, -.30)


def compare(name):
    specs = [(1., .4), (.98, .45 if name == "short" else 1.5)]
    quotes = [Quote(k, t, float(heston_calls(MARKET, k, t, TRUTH, 640, 720))
                    + z * SIGMA, SIGMA) for (k, t), z in zip(specs, NOISE_Z)]
    out = confidence_projection(MARKET, BOX, quotes, 31, tolerance=.00003)
    out["contains_truth"] = (out["projection"] is not None and
                             out["projection"][0] <= variance_swap(TRUTH) <= out["projection"][1])
    out["quotes"] = [vars(q) for q in quotes]
    return name, out


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        panels = dict(pool.map(compare, ("short", "spread")))
    result = dict(box=BOX, truth=TRUTH, target=float(variance_swap(TRUTH)),
                  noise_standardized=NOISE_Z, panels=panels)
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    for name, panel in panels.items():
        print(name, panel)
