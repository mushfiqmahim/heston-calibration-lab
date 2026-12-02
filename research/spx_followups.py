"""Follow-up analyses of the 2022 SPX AM equal-budget study.

These analyses were added after the locked test results were known, so they
are robustness checks, not confirmatory tests. They reuse the original data
handling, quote selection and holdout split from research/spx_2022.py and
change one thing at a time:

* baseline         fixed 3% discounting, original parameter bounds
* parity_discount  per-expiry discount factor estimated from put-call parity
* wide_bounds      fixed 3% discounting, much wider parameter bounds

For every variant both arms are scored on the same held-out contracts by
maturity bucket (<=90, 90-180, >180 days), in index points and in
Black implied-volatility points. Only aggregate statistics are written.

Usage:
    python -m research.spx_followups /path/to/options_sample_2022H2.zip \
        --output results/spx_followups.json --workers 2
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import date
import hashlib
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import ndtr

from hestonlab.pricing import LOW, HIGH, heston_calls
from research.spx_2022 import (ARCHIVE_SHA, MARKET, BUDGET, read_day, stratified,
                               year_fraction)

ORIGINAL_BOUNDS = (LOW, HIGH)
WIDE_BOUNDS = (np.array([0.001, 0.01, 0.001, 0.01, -0.99]),
               np.array([0.50, 20.0, 0.50, 3.0, 0.99]))
START_PARAMS = ([.04, 2, .04, .5, -.6], [.08, .5, .03, .7, -.7], [.02, 4, .08, .25, -.3])
VARIANTS = {
    "baseline": dict(discount="fixed", bounds=ORIGINAL_BOUNDS),
    "parity_discount": dict(discount="parity", bounds=ORIGINAL_BOUNDS),
    "wide_bounds": dict(discount="fixed", bounds=WIDE_BOUNDS),
}
BUCKETS = {"le90": (0, 90), "90to180": (90, 180), "gt180": (180, 10_000)}
FIXED_RATE = 0.03


def fit_bounded(k, t, target, weight, ix, bounds):
    """Same estimator as hestonlab.calibration.fit, with explicit bounds."""
    low, high = bounds
    span = high - low
    decode = lambda x: low + span * np.asarray(x)
    k, t, target, weight = (np.asarray(a)[ix] for a in (k, t, target, weight))

    def residual(x):
        return (heston_calls(MARKET, k, t, decode(x), 320, 360.) - target) / weight

    starts = [np.clip((np.asarray(p) - low) / span, 1e-6, 1 - 1e-6) for p in START_PARAMS]
    sols = [least_squares(residual, x, bounds=(0., 1.), max_nfev=180,
                          ftol=1e-9, xtol=1e-9, gtol=1e-9) for x in starts]
    best = min(sols, key=lambda s: np.dot(s.fun, s.fun))
    return best, decode(best.x)


def parity_discount(chain, reference, t):
    """Discount factor from OLS of (call mid - put mid) on strike: C - P = D(F - K)."""
    k = np.array(reference)
    diff = np.array([(sum(chain[x, "call"]) - sum(chain[x, "put"])) / 2 for x in reference])
    slope = np.polyfit(k, diff, 1)[0]
    d = -slope
    rate = -np.log(d) / t if d > 0 else np.nan
    return (d, rate, True) if np.isfinite(rate) and -0.01 <= rate <= 0.10 else (
        np.exp(-FIXED_RATE * t), FIXED_RATE, False)


def split_chain(chain, spot, t, discount_rule):
    """research.spx_2022.split_chain with a choice of discount factor."""
    pairs = sorted(k for k, side in chain if side == "call" and chain[k, side]
                   and chain.get((k, "put")))
    reference = sorted((k for k in pairs if .97 <= k / spot <= 1.03),
                       key=lambda k: (abs(k - spot), k))[:10]
    if len(reference) != 10:
        return [], None, None
    if discount_rule == "parity":
        discount, rate, estimated = parity_discount(chain, reference, t)
    else:
        discount, rate, estimated = np.exp(-FIXED_RATE * t), FIXED_RATE, False
    parity = []
    for k in reference:
        cb, ca = chain[k, "call"]
        pb, pa = chain[k, "put"]
        parity.append((k + (cb - pa) / discount, k + (ca - pb) / discount))
    lo, hi = max(p[0] for p in parity), min(p[1] for p in parity)
    forward = (lo + hi) / 2 if lo <= hi else float(np.median(np.mean(parity, axis=1)))
    if not .85 <= forward / spot <= 1.15:
        return [], None, None
    records = []
    for k in pairs:
        if k in reference or not .85 <= k / forward <= 1.15:
            continue
        bid, ask = chain[k, "put" if k < forward else "call"]
        mid = (bid + ask) / 2
        if ask - bid > .50 * mid:
            continue
        records.append((t, k / forward, mid, (ask - bid) / 2, discount * forward))
    return records, lo <= hi, dict(rate=rate, estimated=estimated, days=t * 365)


def black_otm(k, t, vol):
    """Out-of-the-money Black price per unit of discounted forward."""
    sd = vol * np.sqrt(t)
    d1 = (-np.log(k) + sd * sd / 2) / sd
    d2 = d1 - sd
    return np.where(k < 1, k * ndtr(-d2) - ndtr(-d1), ndtr(d1) - k * ndtr(d2))


def implied_vols(k, t, otm_price):
    """Black implied vols for normalized OTM prices; NaN where none exists."""
    out = np.full(len(k), np.nan)
    for i, (ki, ti, pi) in enumerate(zip(k, t, otm_price)):
        if not 0 < pi < (ki if ki < 1 else 1):
            continue
        try:
            out[i] = brentq(lambda v: black_otm(ki, ti, v) - pi, 1e-4, 5.0, xtol=1e-10)
        except ValueError:
            pass
    return out


def analyze_variant(chains, spot, day, rule, bounds):
    train, holdout, rates = [], [], []
    for expiry, chain in sorted(chains.items()):
        t = year_fraction(day, expiry, "SPX")
        records, intersect, info = split_chain(chain, spot, t, rule)
        if intersect is None:
            continue
        rates.append(info)
        for i, record in enumerate(records):
            (holdout if i % 4 == 2 else train).append(record)
    if not train or not holdout:
        return dict(failure="missing_train_or_holdout")
    t, k, mid, halfspread, scale = np.asarray(train + holdout).T
    h = np.arange(len(train), len(t))
    train_ix = np.arange(len(train))
    short_ix = train_ix[t[train_ix] <= 90 / 365]
    if len(short_ix) < BUDGET or len(np.unique(t[short_ix])) < 2:
        return dict(failure="insufficient_short_pool")
    panels = {"short": stratified(short_ix), "spread": stratified(train_ix)}
    if len(np.unique(t[panels["short"]])) < 2 or not np.any(t[panels["spread"]] > 90 / 365):
        return dict(failure="insufficient_training_maturity_contrast")
    intrinsic = scale * np.maximum(1 - k, 0)
    target = (mid + intrinsic) / scale
    weight = np.maximum(halfspread, .10) / scale
    market_iv = implied_vols(k[h], t[h], mid[h] / scale[h])
    days = t[h] * 365
    out = dict(holdout=len(h), rates=dict(
        estimated_share=float(np.mean([r["estimated"] for r in rates])),
        median_rate=float(np.median([r["rate"] for r in rates])),
        median_rate_long=float(np.median([r["rate"] for r in rates if r["days"] > 180] or [np.nan]))),
        arms={})
    for name, ix in panels.items():
        sol, params = fit_bounded(k, t, target, weight, ix, bounds)
        price = heston_calls(MARKET, k[h], t[h], params, 640, 720.) * scale[h] - intrinsic[h]
        model_iv = implied_vols(k[h], t[h], price / scale[h])
        err, iv_err = price - mid[h], model_iv - market_iv
        arm = dict(success=bool(sol.success),
                   boundary=bool(np.any((sol.x < 1e-5) | (sol.x > 1 - 1e-5))),
                   params=[float(x) for x in params], buckets={})
        for bucket, (lo, hi) in {"all": (0, 10_000), **BUCKETS}.items():
            m = (days > lo) & (days <= hi)
            ok = m & np.isfinite(iv_err)
            arm["buckets"][bucket] = dict(
                n=int(m.sum()),
                rmse=float(np.sqrt(np.mean(err[m] ** 2))) if m.any() else None,
                iv_n=int(ok.sum()),
                iv_rmse_pts=float(100 * np.sqrt(np.mean(iv_err[ok] ** 2))) if ok.any() else None)
        out["arms"][name] = arm
    if not all(a["success"] for a in out["arms"].values()):
        out["failure"] = "optimizer"
    return out


def analyze_member(path, member):
    day = date.fromisoformat(member["name"][:10])
    with zipfile.ZipFile(path) as archive:
        raw = archive.read("day_by_date/" + member["name"])
    if len(raw) != member["bytes"] or hashlib.sha256(raw).hexdigest() != member["sha256"]:
        raise ValueError(f"Manifest byte or hash mismatch on {day}")
    chains, _, spots, rows = read_day(raw, day)
    if rows != member["rows"]:
        raise ValueError(f"Manifest row count mismatch on {day}")
    spot = next(iter(spots["SPX"])) if len(spots["SPX"]) == 1 else None
    report = dict(date=str(day))
    for name, v in VARIANTS.items():
        report[name] = (analyze_variant(chains["SPX"], spot, day, v["discount"], v["bounds"])
                        if spot else dict(failure="no_unique_am_close"))
    return report


def block_interval(diff, rng, length=5, draws=5000):
    n = len(diff)
    starts = rng.integers(n, size=(draws, (n + length - 1) // length))
    idx = ((starts[:, :, None] + np.arange(length)) % n).reshape(draws, -1)[:, :n]
    sample = diff[idx]
    ok = np.isfinite(sample).sum(axis=1)
    means = np.nansum(sample, axis=1)[ok > 0] / ok[ok > 0]
    return np.quantile(means, [.025, .975]).tolist()


def summarize(days, variant):
    rng = np.random.default_rng(20261202)
    usable = [d[variant] for d in days if "failure" not in d[variant]]
    out = dict(paired_dates=len(usable),
               boundary_hits={a: sum(u["arms"][a]["boundary"] for u in usable)
                              for a in ("short", "spread")},
               median_parity_rate=float(np.median([u["rates"]["median_rate"] for u in usable])),
               parity_estimated_share=float(np.mean([u["rates"]["estimated_share"] for u in usable])),
               buckets={})
    for bucket in ("all", *BUCKETS):
        res = {}
        for metric in ("rmse", "iv_rmse_pts"):
            vals = np.array([[u["arms"][a]["buckets"][bucket][metric] if
                              u["arms"][a]["buckets"][bucket][metric] is not None else np.nan
                              for a in ("short", "spread")] for u in usable], float)
            diff = vals[:, 0] - vals[:, 1]
            res[metric] = dict(short=float(np.nanmean(vals[:, 0])),
                               spread=float(np.nanmean(vals[:, 1])),
                               short_minus_spread=float(np.nanmean(diff)),
                               spread_better_days=int(np.sum(diff > 0)),
                               days=int(np.isfinite(diff).sum()),
                               block95=block_interval(diff, rng))
        res["holdout_quotes"] = int(sum(u["arms"]["short"]["buckets"][bucket]["n"] for u in usable))
        out["buckets"][bucket] = res
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--limit", type=int, default=None, help="first N test dates (smoke test)")
    args = parser.parse_args()
    sha = hashlib.sha256()
    with args.archive.open("rb") as handle:
        for block in iter(lambda: handle.read(2**20), b""):
            sha.update(block)
    if sha.hexdigest() != ARCHIVE_SHA:
        raise ValueError("Archive SHA-256 mismatch")
    with zipfile.ZipFile(args.archive) as archive:
        manifest = json.loads(archive.read("day_by_date/manifest.json"))["files"]
    selected = sorted((m for m in manifest if m["name"][:10] >= "2022-09-01"),
                      key=lambda m: m["name"])
    if len(selected) != 84:
        raise ValueError("Incorrect test date count")
    selected = selected[:args.limit] if args.limit else selected
    days = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for report in pool.map(analyze_member, [args.archive] * len(selected), selected):
            days.append(report)
            print(report["date"], *(f"{v}:{report[v].get('failure', 'ok')}" for v in VARIANTS),
                  flush=True)
    for d in days:  # keep fitted parameters out of the public summary file size
        for v in VARIANTS:
            for arm in d[v].get("arms", {}).values():
                arm["params"] = [round(x, 6) for x in arm["params"]]
    result = dict(archive_sha256=ARCHIVE_SHA, phase="test", status="post-hoc follow-up",
                  variants={v: dict(discount=VARIANTS[v]["discount"],
                                    low=VARIANTS[v]["bounds"][0].tolist(),
                                    high=VARIANTS[v]["bounds"][1].tolist()) for v in VARIANTS},
                  summary={v: summarize(days, v) for v in VARIANTS}, days=days)
    args.output.write_text(json.dumps(clean(result), indent=2, allow_nan=False) + "\n")


def clean(x):
    """Replace NaN with None so the JSON stays strict."""
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [clean(v) for v in x]
    return None if isinstance(x, float) and not np.isfinite(x) else x


if __name__ == "__main__":
    main()
