"""Descriptive near-optimal variance witnesses for actual sample quote fits."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from hestonlab.market_data import normalize_quotes
from hestonlab.pricing import Market,heston_calls,variance_swap,LOW,HIGH
from hestonlab.calibration import encode,decode
from research.cboe_sample import load_legacy_sample,load_modern_sample


def study(path,loader,report_file):
    raw,source=loader(path)
    records,_=normalize_quotes(raw)
    t,k,c,sigma=[np.array([r[name] for r in records]) for name in
                 ("maturity","ratio","normalized_call","weight_scale")]
    train=np.where(np.array([r["split"]=="train" for r in records]))[0]
    m=Market(spot=1.,rate=0.,dividend=0.)
    baseline=json.loads(Path(report_file).read_text())["analysis"]["models"]
    out={}
    for label,ids in [("short",train[t[train]<=.5]),("full",train)]:
        p0=np.array(baseline[label]["parameters"])
        x0=encode(p0)
        free=[0,2,3,4]
        def residual(x):
            return (heston_calls(m,k[ids],t[ids],decode(x),320,360.)-c[ids])/sigma[ids]
        def loss(x):
            r=residual(x);return float(r@r)
        threshold=1.05*loss(x0)
        tested=[]
        for kap in np.unique(np.clip(p0[1]*np.array([.50,.70,.85,.95,1.,1.05,1.15,1.30,1.60]),LOW[1],HIGH[1])):
            fixed=(kap-LOW[1])/(HIGH[1]-LOW[1])
            def construct(y):
                x=x0.copy();x[1]=fixed;x[free]=y;return x
            fit=least_squares(lambda y:residual(construct(y)),x0[free],bounds=(0.,1.),
                              max_nfev=100,ftol=1e-8,xtol=1e-8,gtol=1e-8)
            x=construct(fit.x);par=decode(x);value=loss(x)
            tested.append(dict(kappa=float(kap),relative_loss=float(value/loss(x0)),
                               variance_1y=float(variance_swap(par)),parameters=par.tolist(),
                               solver_success=bool(fit.success),within_5pct=bool(value<=threshold)))
        # The baseline itself is always a verified witness, even if a profile fit fails.
        accepted=[float(variance_swap(p0))]+[r["variance_1y"] for r in tested if r["within_5pct"]]
        out[label]=dict(training_quotes=len(ids),baseline_variance=float(variance_swap(p0)),
                        tested=len(tested),accepted_profile_points=sum(r["within_5pct"] for r in tested),
                        observed_witness_range=[min(accepted),max(accepted)],
                        volatility_equivalent_range=[float(np.sqrt(min(accepted))),float(np.sqrt(max(accepted)))],
                        observations=tested)
        print(source["quote_date"],label,out[label]["observed_witness_range"],flush=True)
    return dict(date=source["quote_date"],threshold="1.05 times reference weighted SSE",results=out)


def main():
    p=argparse.ArgumentParser();p.add_argument("legacy");p.add_argument("modern");args=p.parse_args()
    report=[study(args.legacy,load_legacy_sample,"results/cboe_sample.json"),
            study(args.modern,load_modern_sample,"results/cboe_modern_sample.json")]
    Path("results/cboe_variance_profile.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
