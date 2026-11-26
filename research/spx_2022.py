"""Date-split, equal-budget Heston pilot for the HistoricalData.net sample."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from datetime import date, datetime, time
import hashlib
import io
import json
from pathlib import Path
from zoneinfo import ZoneInfo
import zipfile

import numpy as np

from hestonlab.calibration import decode, encode, fit
from hestonlab.pricing import Market, heston_calls


ARCHIVE_SHA = "8517b069f4d41e44f950dc79a3cdab694359b0fae91664190011e39dd8e48b76"
ET = ZoneInfo("America/New_York")
UTC = ZoneInfo("UTC")
HALF_DAY = date(2022, 11, 25)
MARKET = Market(spot=1, rate=0, dividend=0)
STARTS = [encode(p) for p in ([.04, 2, .04, .5, -.6], [.08, .5, .03, .7, -.7],
                            [.02, 4, .08, .25, -.3])]
BUDGET = 48


def year_fraction(day, expiry, root):
    start = datetime.combine(day, time(13 if day == HALF_DAY else 16), ET)
    terminal = time(9, 30) if root == "SPX" else time(13 if expiry == HALF_DAY else 16)
    end = datetime.combine(expiry, terminal, ET)
    return (end.astimezone(UTC) - start.astimezone(UTC)).total_seconds() / (365 * 86400)


def read_day(raw, day):
    chains = {"SPX": defaultdict(dict), "SPXW": defaultdict(dict)}
    stats = {root: Counter() for root in chains}
    spots = {root: set() for root in chains}
    rows = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    count = 0
    for row in rows:
        count += 1
        root = row["underlying"]
        if root not in chains:
            continue
        if row["quote_date"] != day.isoformat():
            raise ValueError("Quote date differs from archive member")
        expected = "AM" if root == "SPX" else "PM"
        if row["settlement_time"] != expected or row["style"] != "E":
            stats[root]["settlement_or_style_mismatch"] += 1
            continue
        if row["quote_time"].strip():
            stats[root]["nonblank_quote_time"] += 1
        try:
            spot = float(row["underlying_close"])
            if np.isfinite(spot) and spot > 0:
                spots[root].add(spot)
            strike, bid, ask = (float(row[k]) for k in ("strike", "bid", "ask"))
        except ValueError:
            continue
        expiry = date.fromisoformat(row["expiration"])
        side = row["type"]
        if expiry <= day or side not in ("call", "put") or not (
            np.isfinite([strike, bid, ask]).all() and strike > 0 and 0 < bid <= ask
        ):
            continue
        stats[root]["basic_quotes"] += 1
        if not 21 <= (expiry - day).days <= 550:
            continue
        key = (strike, side)
        chain = chains[root][expiry]
        if key in chain:
            chain[key] = None
            stats[root]["duplicate_rows"] += 1
        else:
            chain[key] = (bid, ask)
    return chains, stats, spots, count


def split_chain(chain, spot, t):
    pairs = sorted(k for k, side in chain if side == "call" and chain[k, side]
                   and chain.get((k, "put")))
    reference = sorted((k for k in pairs if .97 <= k / spot <= 1.03),
                       key=lambda k: (abs(k - spot), k))[:10]
    if len(reference) != 10:
        return [], None
    discount = np.exp(-.03 * t)
    parity = []
    for k in reference:
        cb, ca = chain[k, "call"]
        pb, pa = chain[k, "put"]
        parity.append((k + (cb - pa) / discount, k + (ca - pb) / discount))
    lo, hi = max(p[0] for p in parity), min(p[1] for p in parity)
    forward = (lo + hi) / 2 if lo <= hi else float(np.median(np.mean(parity, axis=1)))
    if not .85 <= forward / spot <= 1.15:
        return [], None
    records = []
    for k in pairs:
        if k in reference or not .85 <= k / forward <= 1.15:
            continue
        bid, ask = chain[k, "put" if k < forward else "call"]
        mid = (bid + ask) / 2
        if ask - bid > .50 * mid:
            continue
        records.append((t, k / forward, mid, (ask - bid) / 2, discount * forward))
    return records, lo <= hi


def stratified(indices):
    return indices[((np.arange(BUDGET) + .5) * len(indices) / BUDGET).astype(int)]


def scores(pred, mid, halfspread):
    error = abs(pred - mid)
    return dict(n=len(error), rmse=float(np.sqrt(np.mean(error**2))),
                band_rmse=float(np.sqrt(np.mean(np.maximum(error - halfspread, 0)**2))),
                inside=float(np.mean(error <= halfspread))) if len(error) else dict(n=0)


def analyze(chains, spot, day, root):
    train, holdout = [], []
    reference_expiries = Counter()
    for expiry, chain in sorted(chains.items()):
        records, intersect = split_chain(chain, spot, year_fraction(day, expiry, root))
        if intersect is None:
            continue
        reference_expiries["intersection" if intersect else "fallback"] += 1
        for i, record in enumerate(records):
            (holdout if i % 4 == 2 else train).append(record)
    out = dict(reference_expiries=dict(reference_expiries), eligible_train=len(train),
               holdout=len(holdout))
    if not train or not holdout:
        return dict(out, failure="missing_train_or_holdout")
    t, k, mid, halfspread, scale = np.asarray(train + holdout).T
    h = np.arange(len(train), len(t))
    train_ix = np.arange(len(train))
    short_ix = train_ix[t[train_ix] <= 90 / 365]
    if len(short_ix) < BUDGET or len(np.unique(t[short_ix])) < 2:
        return dict(out, failure="insufficient_short_pool")
    panels = {"short": stratified(short_ix), "spread": stratified(train_ix)}
    if len(np.unique(t[panels["short"]])) < 2 or not np.any(t[panels["spread"]] > 90 / 365):
        return dict(out, failure="insufficient_training_maturity_contrast")
    intrinsic = scale * np.maximum(1 - k, 0)
    target = (mid + intrinsic) / scale
    weight = np.maximum(halfspread, .10) / scale
    arms = {}
    for name, ix in panels.items():
        sol = fit(MARKET, k, t, target, weight, STARTS, ix, nodes=320, cutoff=360.)
        params = decode(sol.x)
        price = heston_calls(MARKET, k[h], t[h], params, 320, 360.) * scale[h] - intrinsic[h]
        refined = heston_calls(MARKET, k[h], t[h], params, 640, 720.) * scale[h] - intrinsic[h]
        gap = float(np.max(abs(price - refined)))
        expiry = np.unique(t[ix])
        same = np.isin(t[h], expiry)
        inside = (t[h] >= expiry[0]) & (t[h] <= expiry[-1])
        groups = {"all": np.ones(len(h), dtype=bool), "same_expiry": same,
                  "unseen_inside_range": inside & ~same, "outside_range": ~inside}
        finite = bool(np.isfinite(refined).all() and np.isfinite(gap))
        arms[name] = dict(success=bool(sol.success), status=int(sol.status), nfev=int(sol.nfev),
                          boundary=bool(np.any((sol.x < 1e-5) | (sol.x > 1 - 1e-5))),
                          finite=finite, max_refinement_gap=gap if finite else None,
                          train_quotes=len(ix), maturities=len(expiry),
                          min_days=float(expiry[0] * 365), max_days=float(expiry[-1] * 365))
        if arms[name]["finite"]:
            arms[name]["scores"] = {key: scores(refined[m], mid[h][m], halfspread[h][m])
                                    for key, m in groups.items()}
    out["arms"] = arms
    failures = [name for name, arm in arms.items() if not (
        arm["success"] and arm["finite"] and arm["max_refinement_gap"] <= .05)]
    if failures:
        out["failure"] = "optimizer_or_numerics:" + ",".join(failures)
    return out


def summarize(days, root):
    usable = [d[root] for d in days if "failure" not in d[root]]
    result = dict(intended_dates=len(days), paired_dates=len(usable),
                  paired_date_coverage=len(usable) / len(days),
                  failures=dict(Counter(d[root]["failure"] for d in days if "failure" in d[root])),
                  holdout_quotes=sum(d["holdout"] for d in usable), outcomes={}, strata={})
    if not usable:
        return result
    rng = np.random.default_rng(20221126)
    for metric in ("rmse", "band_rmse", "inside"):
        values = np.array([[a["arms"][arm]["scores"]["all"][metric] for arm in ("short", "spread")]
                           if "failure" not in a else [np.nan, np.nan]
                           for a in (d[root] for d in days)])
        diff = values[:, 0] - values[:, 1]
        stats = dict(short=float(np.nanmean(values[:, 0])), spread=float(np.nanmean(values[:, 1])),
                     short_minus_spread=float(np.nanmean(diff)), block95={})
        for length in (3, 5, 10):
            n = len(days)
            starts = rng.integers(n, size=(5000, (n + length - 1) // length))
            idx = ((starts[:, :, None] + np.arange(length)) % n).reshape(5000, -1)[:, :n]
            draws = diff[idx]
            observed = np.isfinite(draws).sum(axis=1)
            means = np.nansum(draws, axis=1)[observed > 0] / observed[observed > 0]
            stats["block95"][str(length)] = np.quantile(means, [.025, .975]).tolist()
        result["outcomes"][metric] = stats
    for arm in ("short", "spread"):
        groups = result["strata"][arm] = {}
        for name in ("same_expiry", "unseen_inside_range", "outside_range"):
            sc = [d["arms"][arm]["scores"][name] for d in usable]
            sc = [s for s in sc if s["n"]]
            groups[name] = dict(dates=len(sc), quotes=sum(s["n"] for s in sc),
                                **{k: float(np.mean([s[k] for s in sc]))
                                   for k in ("rmse", "band_rmse", "inside")} if sc else {})
    return result


def analyze_member(path, member):
    day = date.fromisoformat(member["name"][:10])
    with zipfile.ZipFile(path) as archive:
        raw = archive.read("day_by_date/" + member["name"])
    if len(raw) != member["bytes"] or hashlib.sha256(raw).hexdigest() != member["sha256"]:
        raise ValueError(f"Manifest byte or hash mismatch on {day}")
    chains, stats, spots, rows = read_day(raw, day)
    if rows != member["rows"]:
        raise ValueError(f"Manifest row count mismatch on {day}")
    # Use the AM spot for both roots; PM's vendor spot can disagree.
    spot = next(iter(spots["SPX"])) if len(spots["SPX"]) == 1 else None
    report = dict(date=str(day), manifest_rows=rows,
                  vendor_close_disagreement=spots["SPX"] != spots["SPXW"])
    for root in chains:
        result = analyze(chains[root], spot, day, root) if spot else dict(failure="no_unique_am_close")
        report[root] = dict(result, import_counts=dict(stats[root]))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("phase", choices=("development", "test"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    with args.archive.open("rb") as handle:
        sha = hashlib.sha256()
        for block in iter(lambda: handle.read(2**20), b""):
            sha.update(block)
    if sha.hexdigest() != ARCHIVE_SHA:
        raise ValueError("Archive SHA-256 mismatch")
    with zipfile.ZipFile(args.archive) as archive:
        manifest = json.loads(archive.read("day_by_date/manifest.json"))["files"]
    selected = sorted((m for m in manifest if (m["name"][:10] < "2022-09-01") ==
                       (args.phase == "development")), key=lambda m: m["name"])
    if len(manifest) != 127 or len(selected) != (43 if args.phase == "development" else 84):
        raise ValueError("Incorrect manifest date counts")
    days = []
    with ProcessPoolExecutor(max_workers=args.workers) as workers:
        for report in workers.map(analyze_member, [args.archive] * len(selected), selected):
            days.append(report)
            print(report["date"], *(f"{r}:{report[r].get('failure', 'paired')}"
                                    for r in ("SPX", "SPXW")), flush=True)
    result = dict(archive_sha256=ARCHIVE_SHA, phase=args.phase, manifest_verified=len(days),
                  summary={root: summarize(days, root) for root in ("SPX", "SPXW")}, days=days)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
