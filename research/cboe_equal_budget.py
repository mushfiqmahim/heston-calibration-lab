"""Equal-count maturity design comparison on the two official sample dates."""
import argparse
import json
from pathlib import Path
import numpy as np
from hestonlab.market_data import normalize_quotes
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.calibration import fit,encode,decode
from research.cboe_sample import load_legacy_sample,load_modern_sample


def study(rows,source):
    records,parity=normalize_quotes(rows)
    t,k,c,sigma,scale=[np.array([r[key] for r in records]) for key in
                       ("maturity","ratio","normalized_call","weight_scale","forward")]
    scale*=np.array([r["discount"] for r in records])
    train=np.where(np.array([r["split"]=="train" for r in records]))[0]
    held=np.where(np.array([r["split"]=="holdout" for r in records]))[0]
    short=train[t[train]<=.5];budget=len(short)
    rng=np.random.default_rng(50031)
    # Forward-normalized pricing must use zero carry.
    market=Market(spot=1.,rate=0.,dividend=0.)
    starts=[encode([.04,2.,.04,.5,-.6]),encode([.08,.5,.03,.7,-.7]),
            encode([.02,4.,.08,.25,-.3])]
    result=[]
    def run(name,ids):
        sol=fit(market,k,t,c,sigma,starts,ids,nodes=320,cutoff=360.)
        p=decode(sol.x)
        pred=heston_calls(market,k,t,p,320,360.)
        def rmse(ii):
            return float(np.sqrt(np.mean(((pred[ii]-c[ii])*scale[ii])**2)))
        result.append(dict(method=name,quotes=len(ids),maturities=len(np.unique(t[ids])),
                           heldout_index_rmse=rmse(held),long_holdout_index_rmse=rmse(held[t[held]>.5]),
                           fitted_variance_swap_1y=float(variance_swap(p)),success=bool(sol.success),
                           at_parameter_boundary=bool(np.any(sol.x<1e-5)|np.any(sol.x>1-1e-5))))
    run("short",short)
    # Allocate the same count in evenly spaced sorted maturity/strike strata.
    order=train[np.lexsort((k[train],t[train]))]
    boundaries=np.linspace(0,len(order),budget+1,dtype=int)
    for rep in range(5):
        ids=np.array([rng.choice(order[boundaries[i]:boundaries[i+1]]) for i in range(budget)])
        run("spread",ids)
        print(source["quote_date"],rep+1,flush=True)
    spread=[r for r in result if r["method"]=="spread"]
    return dict(source=source["quote_date"],budget=budget,holdout=len(held),trials=result,
                spread_mean_holdout_rmse=float(np.mean([r["heldout_index_rmse"] for r in spread])),
                spread_range_holdout_rmse=[min(r["heldout_index_rmse"] for r in spread),
                                           max(r["heldout_index_rmse"] for r in spread)])


def main():
    p=argparse.ArgumentParser();p.add_argument("legacy");p.add_argument("modern");args=p.parse_args()
    reports=[]
    for path,loader in [(args.legacy,load_legacy_sample),(args.modern,load_modern_sample)]:
        rows,source=loader(path)
        reports.append(study(rows,source))
    Path("results/cboe_equal_budget.json").write_text(json.dumps(reports,indent=2)+"\n")
    print(json.dumps(reports,indent=2))


if __name__=="__main__":main()
