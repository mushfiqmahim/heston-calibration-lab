"""Conservative continuum cell projection on a fixed matched-drift subfamily."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import numpy as np
from scipy.stats import chi2
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.uncertainty import whiten,box_radius,drift_entropy_price_bound,project_interval,directional_box_lower


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--cells",type=int,default=1024)
    parser.add_argument("--suffix",default="")
    args=parser.parse_args()
    m=Market()
    # Inverse-moment condition kappa*theta>xi^2 holds on this whole interval.
    v,a,xi,rho=.04,.03,.2,-.65
    lower,upper=.4,6.
    N=args.cells
    edges=np.linspace(lower,upper,N+1)
    mid=(edges[:-1]+edges[1:])/2
    width=(edges[1:]-edges[:-1])/2
    p=lambda k:[v,k,v+a/k,xi,rho]
    truth_k=np.linspace(lower+.047,upper-.031,12)
    rng=np.random.default_rng(73522)
    rows=[];checks={}
    for label,maturities in [("short",[.02,.08]),("spread",[.02,.25,1.,2.])]:
        k,t=np.meshgrid([90.,95.,100.,105.,110.],maturities);k,t=k.ravel(),t.ravel()
        n=len(k)
        cov=.1**2*(.6*np.eye(n)+.4*(t[:,None]==t[None,:]))
        means=np.array([heston_calls(m,k,t,p(ka),384,650.) for ka in mid])
        # Refinement is a diagnostic, not a certified quadrature enclosure.
        refinement=np.array([heston_calls(m,k,t,p(ka),640,1000.) for ka in mid])
        numerical_disagreement=float(np.max(np.abs(means-refinement)))
        b=np.array([drift_entropy_price_bound(p(ka),w,t,k,m.rate) for ka,w in zip(mid,width)])
        # A declared numerical buffer, not a proven integration error bound.
        b=b+1e-5
        rad=box_radius(b,cov)
        threshold=np.sqrt(chi2.ppf(.95,n))
        wm=whiten(means,cov)
        lo=np.asarray([variance_swap(p(x)) for x in edges[1:]])
        hi=np.asarray([variance_swap(p(x)) for x in edges[:-1]])
        midpoint_targets=np.asarray([variance_swap(p(x)) for x in mid])
        truths=np.array([heston_calls(m,k,t,p(ka),640,1000.) for ka in truth_k])
        checks[label]=dict(numerical_refinement_max=numerical_disagreement,
                          declared_numerical_buffer=1e-5,median_cell_radius=float(np.median(rad)))
        for ka,truth in zip(truth_k,truths):
            target=variance_swap(p(ka))
            cell=int(np.searchsorted(edges,ka,side="right")-1)
            for obs in truth+rng.multivariate_normal(np.zeros(n),cov,size=100):
                dist=np.linalg.norm(wm-whiten(obs,cov),axis=1)
                triangle=dist<=threshold+rad
                direction=directional_box_lower(obs,means,b,cov)<=threshold
                for method,mask in [("unbuffered_grid",dist<=threshold),("outer_cells",triangle),
                                    ("directional_cells",triangle & direction)]:
                    # Unbuffered uses grid point targets; outer uses full cell ranges.
                    mt=midpoint_targets if method=="unbuffered_grid" else lo
                    interval=project_interval(mask,mt,mt if method=="unbuffered_grid" else hi)
                    rows.append(dict(panel=label,kappa=float(ka),method=method,
                                     true_cell_accepted=bool(mask[cell]),covered=bool(interval and interval[0]<=target<=interval[1]),
                                     empty=interval is None,width=interval[1]-interval[0] if interval else ""))
        print(label,checks[label],flush=True)
    out=Path("results")
    with gzip.open(out/f"continuous_confidence{args.suffix}.csv.gz","wt",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary={}
    for label in ["short","spread"]:
        summary[label]={}
        for method in ["unbuffered_grid","outer_cells","directional_cells"]:
            arows=[r for r in rows if r["panel"]==label and r["method"]==method]
            summary[label][method]=dict(trials=len(arows),target_coverage=float(np.mean([r["covered"] for r in arows])),
                true_cell_acceptance=float(np.mean([r["true_cell_accepted"] for r in arows])),
                empty_fraction=float(np.mean([r["empty"] for r in arows])),
                mean_nonempty_width=float(np.mean([r["width"] for r in arows if not r["empty"]])))
    report=dict(cells=N,kappa_interval=[lower,upper],fixed_initial_variance=v,fixed_initial_drift=a,
                fixed_xi=xi,fixed_rho=rho,diagnostics=checks,summary=summary)
    (out/f"continuous_confidence{args.suffix}.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":main()
