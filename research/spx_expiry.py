"""SPX AM whole-expiry follow-up using the verified 2022 vendor archive."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import date
import hashlib
import json
from pathlib import Path
import zipfile

import numpy as np

from hestonlab.calibration import decode, fit
from hestonlab.pricing import heston_calls
from research.spx_2022 import (
    ARCHIVE_SHA, BUDGET, MARKET, STARTS, read_day, scores, split_chain,
    stratified, summarize, year_fraction,
)


def carry_without_target(t, forwards):
    """Interpolate log forward, extrapolating the last observed local slope."""
    grid = sorted(forwards)
    j = min(max(int(np.searchsorted(grid, t)), 1), len(grid) - 1)
    a, b = grid[j - 1:j + 1]
    return float(np.exp(np.log(forwards[a]) +
                        (t - a) / (b - a) * np.log(forwards[b] / forwards[a])))


def scoring_quotes(chain, spot):
    strikes = sorted(k for k, side in chain if side == "call" and chain[k, side]
                     and chain.get((k, "put")))
    reserved = set(sorted((k for k in strikes if .97 <= k / spot <= 1.03),
                          key=lambda k: (abs(k - spot), k))[:10])
    result = []
    for k in strikes:
        if k in reserved or not .85 <= k / spot <= 1.15:
            continue
        put = k < spot
        bid, ask = chain[k, "put" if put else "call"]
        mid = (bid + ask) / 2
        if ask - bid <= .50 * mid:
            result.append((k, put, mid, (ask - bid) / 2))
    return result


def fit_panel(panel):
    t, k, mid, half, scale = np.array(panel).T
    sol = fit(MARKET, k, t, mid / scale + np.maximum(1 - k, 0),
              np.maximum(half, .10) / scale, STARTS, nodes=320, cutoff=360)
    return sol.success, decode(sol.x), np.unique(t)


def fit_fold(target, rows, forwards, quote_rows, short_fit, spot, kind):
    pool = np.asarray([r for t, chain in rows.items() if t != target for r in chain])
    if len(pool) < BUDGET or len(quote_rows) < 10:
        return dict(failure="insufficient_pool_or_scores")
    spread_fit = fit_panel(pool[stratified(np.arange(len(pool)))])
    if not short_fit[0] or not spread_fit[0]:
        return dict(failure="optimizer")
    spread_grid = spread_fit[2]
    if not (spread_grid[0] < target < spread_grid[-1] if kind == "interpolation"
            else target > spread_grid[-1]):
        return dict(failure="training_geometry")
    alternative = carry_without_target(target, {t: f for t, f in forwards.items()
                                                if t != target})
    strike, put, mid, half = np.array(quote_rows).T
    result = {}
    for rule, forward in [("reference", forwards[target]), ("other_expiries", alternative)]:
        if not .85 <= forward / spot <= 1.15:
            result[rule] = dict(failure="forward_outside_range")
            continue
        arms = {}
        for label, (_, params, _) in [("short", short_fit), ("spread", spread_fit)]:
            scale = np.exp(-.03 * target) * forward
            parity = np.where(put, scale * (1 - strike / forward), 0.)
            refined = heston_calls(MARKET, strike / forward, target, params, 640, 720) * scale - parity
            coarse = heston_calls(MARKET, strike / forward, target, params, 320, 360) * scale - parity
            if not np.isfinite(refined).all() or not np.max(abs(refined - coarse)) <= .05:
                break
            arms[label] = dict(scores={"all": scores(refined, mid, half)})
        result[rule] = (dict(arms=arms, holdout=len(mid)) if len(arms) == 2
                        else dict(failure="quadrature"))
    return dict(result, days_to_expiry=target * 365,
                forward_gap_points=alternative - forwards[target])


def analyze_day(path, member):
    day = date.fromisoformat(member["name"][:10])
    with zipfile.ZipFile(path) as archive:
        raw = archive.read("day_by_date/" + member["name"])
    if len(raw) != member["bytes"] or hashlib.sha256(raw).hexdigest() != member["sha256"]:
        raise ValueError(f"Manifest mismatch on {day}")
    chains, _, spots, count = read_day(raw, day)
    if count != member["rows"] or len(spots["SPX"]) != 1:
        raise ValueError(f"Unexpected row count or spot on {day}")
    spot, = spots["SPX"]
    rows, forwards, targets = {}, {}, {}
    for expiry, chain in sorted(chains["SPX"].items()):
        t = year_fraction(day, expiry, "SPX")
        records, _ = split_chain(chain, spot, t)
        if records:
            rows[t] = records
            forwards[t] = records[0][-1] / np.exp(-.03 * t)
            if t > 90 / 365:
                targets[t] = scoring_quotes(chain, spot)
    result = {"date": str(day)}
    short = [r for t, chain in rows.items() if t <= 90 / 365 for r in chain]
    if len(short) < BUDGET or len(targets) < 2:
        return dict(result, failure="insufficient_maturities_or_short_quotes")
    short_panel = np.asarray(short)[stratified(np.arange(len(short)))]
    short_fit = fit_panel(short_panel)
    if len(short_fit[2]) < 2:
        return dict(result, failure="insufficient_short_maturities")
    longest = max(targets)
    inside = min((t for t in targets if t < longest), key=lambda t: (abs(t * 365 - 180), t))
    for kind, target in [("interpolation", inside), ("extrapolation", longest)]:
        result[kind] = fit_fold(target, rows, forwards, targets[target], short_fit, spot, kind)
    return result


def summarize_fold(days, kind, rule):
    reports = []
    for d in days:
        fold = d.get(kind, d)
        reports.append({"SPX": fold[rule] if rule in fold else {"failure": fold["failure"]}})
    # The shared date bootstrap also expects the three descriptive expiry strata.
    for item in reports:
        for arm in item["SPX"].get("arms", {}).values():
            arm["scores"].update({k: {"n": 0} for k in
                                  ("same_expiry", "unseen_inside_range", "outside_range")})
    result = summarize(reports, "SPX")
    del result["strata"]
    covered = [d[kind] for d, report in zip(days, reports) if "failure" not in report["SPX"]]
    if covered:
        result["median_target_days"] = float(np.median([r["days_to_expiry"] for r in covered]))
        result["median_absolute_forward_gap"] = float(np.median(
            [abs(r["forward_gap_points"]) for r in covered]))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("phase", choices=("development", "followup"))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    sha = hashlib.sha256()
    with args.archive.open("rb") as raw:
        for block in iter(lambda: raw.read(2**20), b""):
            sha.update(block)
    if sha.hexdigest() != ARCHIVE_SHA:
        raise ValueError("Archive SHA-256 mismatch")
    with zipfile.ZipFile(args.archive) as archive:
        entries = json.loads(archive.read("day_by_date/manifest.json"))["files"]
    selected = sorted((e for e in entries if (e["name"][:10] < "2022-09-01") ==
                       (args.phase == "development")), key=lambda e: e["name"])
    expected = 43 if args.phase == "development" else 84
    if len(selected) != expected:
        raise ValueError("Unexpected date coverage")
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        days = list(executor.map(analyze_day, [args.archive] * expected, selected))
    summary = {kind: {rule: summarize_fold(days, kind, rule)
                      for rule in ("reference", "other_expiries")}
               for kind in ("interpolation", "extrapolation")}
    payload = dict(phase=args.phase, archive_sha256=ARCHIVE_SHA, summary=summary)
    args.output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    for kind, rules in summary.items():
        for rule, report in rules.items():
            print(kind, rule, report["paired_dates"], report["outcomes"].get("rmse", {}))


if __name__ == "__main__":
    main()
