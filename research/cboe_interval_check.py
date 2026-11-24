"""Interval-pricing audit at held-out market-derived model inputs.

Only aggregate diagnostics retained. This certifies numerical evaluation
conditional on the fitted parameters/carry, not the accuracy of market quotes.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from hestonlab.market_data import normalize_quotes
from hestonlab.pricing import Market,heston_calls
from hestonlab.interval_pricing import interval_call
from research.cboe_sample import load_legacy_sample,load_modern_sample


def study(path,loader,report_path):
    raw,source=loader(path)
    quotes,_=normalize_quotes(raw)
    report=json.loads(Path(report_path).read_text())
    params=report["analysis"]["models"]["full"]["parameters"]
    held=[r for r in quotes if r["split"]=="holdout"]
    mats=sorted({r["maturity"] for r in held})
    selected=[]
    for mat in [mats[0],mats[-1]]:
        local=[r for r in held if r["maturity"]==mat]
        selected.append(min(local,key=lambda r:abs(r["ratio"]-1.)))
    metrics=[]
    for r in selected:
        k,t=r["ratio"],r["maturity"]
        market=Market(spot=1.,rate=0.,dividend=0.)
        scale=r["forward"]*r["discount"]
        enclosed=interval_call(market,k,t,params,tolerance=1e-6,dps=35)
        reference=float(heston_calls(market,k,t,params,640,720.))
        metrics.append(dict(width_index_points=float(enclosed["width"]*scale),
                            analytic_error_upper_index_points=float(enclosed["analytic_error_upper"]*scale),
                            reference_inside=bool(enclosed["lower"]<=reference<=enclosed["upper"]),
                            panels=enclosed["panels"]))
        print(source["quote_date"],metrics[-1],flush=True)
    return dict(date=source["quote_date"],checks=len(metrics),metrics=metrics)


def main():
    p=argparse.ArgumentParser();p.add_argument("legacy");p.add_argument("modern");args=p.parse_args()
    report=[study(args.legacy,load_legacy_sample,"results/cboe_sample.json"),
            study(args.modern,load_modern_sample,"results/cboe_modern_sample.json")]
    Path("results/cboe_interval_check.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
