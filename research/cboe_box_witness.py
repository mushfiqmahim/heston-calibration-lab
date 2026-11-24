"""Find a holdout spread contradiction robust to numerical pricing and small parameter changes."""
import argparse
import json
from pathlib import Path
import numpy as np
from hestonlab.market_data import normalize_quotes
from hestonlab.pricing import Market,heston_calls
from hestonlab.interval_pricing import interval_call
from research.cboe_sample import load_legacy_sample,load_modern_sample


def study(path,loader,report_file):
    rows,source=loader(path)
    rec,_=normalize_quotes(rows)
    held=[r for r in rec if r["split"]=="holdout"]
    p=np.array(json.loads(Path(report_file).read_text())["analysis"]["models"]["full"]["parameters"])
    k,t,c,w,s=[np.array([r[key] for r in held]) for key in
                ("ratio","maturity","normalized_call","normalized_halfspread","forward")]
    s*=np.array([r["discount"] for r in held])
    m=Market(spot=1.,rate=0.,dividend=0.)
    pred=heston_calls(m,k,t,p,640,720.)
    # Select largest observed index-point excess beyond the quote interval.
    idx=int(np.argmax((abs(pred-c)-w)*s))
    rel=1e-5
    box=list(zip(p-abs(p)*rel,p+abs(p)*rel))
    result=interval_call(m,k[idx],t[idx],box,tolerance=1e-6,dps=35)
    # Decimal representations of computed normalized bands treated as fixed.
    bid,ask=c[idx]-w[idx],c[idx]+w[idx]
    distance=max(bid-result["upper"],result["lower"]-ask,0.)
    out=dict(date=source["quote_date"],chosen_after_fit=True,relative_parameter_halfwidth=rel,
             observed_excess_points=float((abs(pred[idx]-c[idx])-w[idx])*s[idx]),
             entire_box_price_width_points=float(result["width"]*s[idx]),
             separation_from_spread_points=float(distance*s[idx]),
             disjoint=bool(distance>0),
             assumptions="fixed normalized bid/ask interval and estimated carry; conditional interval backend")
    print(out,flush=True)
    return out


def main():
    p=argparse.ArgumentParser();p.add_argument("legacy");p.add_argument("modern");args=p.parse_args()
    report=[study(args.legacy,load_legacy_sample,"results/cboe_sample.json"),
            study(args.modern,load_modern_sample,"results/cboe_modern_sample.json")]
    Path("results/cboe_box_witness.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
