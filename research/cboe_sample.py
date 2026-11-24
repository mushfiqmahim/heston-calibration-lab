"""Reproduce a single-date empirical fit using Cboe's public legacy sample ZIP.

Raw vendor data stays outside the repository; only aggregate diagnostics
and source checksum are written. No market return or realized target is inferred.
"""
import argparse
import csv
import hashlib
import io
import json
import zipfile
from collections import Counter
from datetime import date
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from hestonlab.market_data import normalize_quotes
from hestonlab.pricing import Market,heston_calls,bs_call,variance_swap
from hestonlab.calibration import encode,decode,fit


def load_legacy_sample(path):
    """Read exactly the expected Cboe sample CSV; do not extract arbitrary paths."""
    with zipfile.ZipFile(path) as z:
        members=[n for n in z.namelist() if n.endswith(".csv")]
        if len(members)!=1:raise ValueError("Expected exactly one sample CSV")
        with z.open(members[0]) as raw:
            data=list(csv.DictReader(io.TextIOWrapper(raw)))
    dates={r["quote_date"] for r in data}
    if len(dates)!=1:raise ValueError("Expected one date")
    quote_date=date.fromisoformat(dates.pop())
    rows=[]
    rejected=Counter()
    for r in data:
        if r["underlying_symbol"]!="^SPX" or r["root"]!="SPX":
            rejected["nonstandard_root"]+=1;continue
        t=(date.fromisoformat(r["expiry"])-quote_date).days/365
        if not .25<=t<=2.:
            rejected["maturity"]+=1;continue
        try:
            strike,spot,bid,ask=map(float,[r["strike"],r["underlying_close"],
                                          r["last_bid_price"],r["last_ask_price"]])
        except ValueError:
            rejected["missing_prices"]+=1;continue
        if not np.all(np.isfinite([strike,spot,bid,ask])) or not 0<bid<=ask or spot<=0:
            rejected["invalid_quote"]+=1;continue
        if not .70<=strike/spot<=1.30:
            rejected["moneyness"]+=1;continue
        if (ask-bid)/((ask+bid)/2)>.50:
            rejected["wide_quote"]+=1;continue
        rows.append(dict(maturity=t,strike=strike,type=r["type"],bid=bid,ask=ask))
    return rows,dict(quote_date=str(quote_date),raw_rows=len(data),archive_member=members[0],
                     root="SPX",filtered_input_rows=len(rows),rejected=dict(rejected),
                     archive_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest())


def load_modern_sample(path):
    """Modern official 15:45 snapshot; historical/CGI sample has index levels."""
    with zipfile.ZipFile(path) as z:
        members=[n for n in z.namelist() if n.endswith("_cgi_or_historical.csv")]
        if len(members)!=1:raise ValueError("Expected one historical/CGI sample")
        with z.open(members[0]) as raw:data=list(csv.DictReader(io.TextIOWrapper(raw)))
    dates={r["quote_date"] for r in data}
    if len(dates)!=1:raise ValueError("Expected one date")
    quote_date=date.fromisoformat(dates.pop())
    rows=[];rejected=Counter()
    for r in data:
        if r["underlying_symbol"]!="^SPX" or r["root"]!="SPX":
            rejected["other_underlying_or_root"]+=1;continue
        t=(date.fromisoformat(r["expiration"])-quote_date).days/365
        if not .25<=t<=2.:
            rejected["maturity"]+=1;continue
        try:
            strike,spot,bid,ask=map(float,[r["strike"],r["active_underlying_price_1545"],
                                          r["bid_1545"],r["ask_1545"]])
        except ValueError:
            rejected["missing_prices"]+=1;continue
        if not np.all(np.isfinite([strike,spot,bid,ask])) or not 0<bid<=ask or spot<=0:
            rejected["invalid_quote"]+=1;continue
        if not .70<=strike/spot<=1.30:
            rejected["moneyness"]+=1;continue
        if (ask-bid)/((ask+bid)/2)>.50:
            rejected["wide_quote"]+=1;continue
        rows.append(dict(maturity=t,strike=strike,type=r["option_type"],bid=bid,ask=ask))
    return rows,dict(quote_date=str(quote_date),raw_rows=len(data),archive_member=members[0],
                     root="SPX",snapshot="15:45 ET",filtered_input_rows=len(rows),
                     rejected=dict(rejected),archive_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                     sample_scope="Cboe demonstration sample, possibly incomplete")


def analyze(rows):
    records,parity=normalize_quotes(rows)
    t,k,c,sigma,scale=[np.array([r[key] for r in records]) for key in
                       ("maturity","ratio","normalized_call","weight_scale","forward")]
    scale=scale*np.array([r["discount"] for r in records])
    halfspread=np.array([r["normalized_halfspread"] for r in records])
    train=np.where(np.array([r["split"]=="train" for r in records]))[0]
    held=np.where(np.array([r["split"]=="holdout" for r in records]))[0]
    if len(train)<10 or not len(held) or len(np.unique(t))<2:raise ValueError("Insufficient sample")
    m=Market(spot=1.,rate=0.,dividend=0.)
    starts=[encode([.04,2.,.04,.5,-.6]),encode([.08,.5,.03,.7,-.7]),
            encode([.02,4.,.08,.25,-.3])]
    def metrics(pred,ix):
        err=(pred[ix]-c[ix])*scale[ix]
        return dict(quotes=len(ix),index_point_rmse=float(np.sqrt(np.mean(err*err))),
                    index_point_mae=float(np.mean(abs(err))),
                    normalized_rmse=float(np.sqrt(np.mean((pred[ix]-c[ix])**2))),
                    within_observed_halfspread=float(np.mean(abs(pred[ix]-c[ix])<=halfspread[ix])))
    out={}
    for label,ids in [("short",train[t[train]<=.5]),("full",train)]:
        if len(ids)<5:raise ValueError("Short panel not large enough")
        sol=fit(m,k,t,c,sigma,starts,ids,nodes=320,cutoff=360.)
        p=decode(sol.x)
        prices=heston_calls(m,k,t,p,320,360.)
        ref=heston_calls(m,k,t,p,640,720.)
        out[label]=dict(parameters=p.tolist(),optimizer_success=bool(sol.success),
                        variance_swap_1y=float(variance_swap(p)),
                        train=metrics(prices,ids),common_holdout=metrics(prices,held),
                        common_long_holdout=metrics(prices,held[t[held]>.5]),
                        max_index_point_refinement_disagreement=float(np.max(abs(prices-ref)*scale)),
                        at_parameter_boundary=bool(np.any(sol.x<1e-5)|np.any(sol.x>1-1e-5)))
    # Global constant-volatility BS benchmark; same train and holdout.
    opt=minimize_scalar(lambda s:np.mean(((bs_call(m,k[train],t[train],s)-c[train])/sigma[train])**2),
                        bounds=(.02,1.5),method="bounded")
    flat=bs_call(m,k,t,opt.x)
    term=np.zeros_like(c)
    vols=[]
    for mat in np.unique(t):
        ids=train[t[train]==mat];mask=t==mat
        opt_t=minimize_scalar(lambda s:np.mean(((bs_call(m,k[ids],t[ids],s)-c[ids])/sigma[ids])**2),
                              bounds=(.02,1.5),method="bounded")
        term[mask]=bs_call(m,k[mask],t[mask],opt_t.x)
        vols.append(dict(maturity=float(mat),volatility=float(opt_t.x)))
    out["bs_constant"]=dict(volatility=float(opt.x),train=metrics(flat,train),
                           common_holdout=metrics(flat,held),common_long_holdout=metrics(flat,held[t[held]>.5]))
    out["bs_term_structure"]=dict(volatilities=vols,train=metrics(term,train),
                           common_holdout=metrics(term,held),common_long_holdout=metrics(term,held[t[held]>.5]))
    return dict(usable_quotes=len(records),maturities=len(np.unique(t)),training_quotes=len(train),
                holdout_quotes=len(held),parity_diagnostics=parity,models=out)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("sample_zip")
    parser.add_argument("--modern",action="store_true")
    args=parser.parse_args()
    rows,source=(load_modern_sample if args.modern else load_legacy_sample)(args.sample_zip)
    result=dict(source=source,analysis=analyze(rows))
    Path("results/cboe_modern_sample.json" if args.modern else "results/cboe_sample.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__=="__main__":main()
