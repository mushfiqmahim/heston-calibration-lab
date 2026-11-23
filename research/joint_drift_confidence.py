"""Two-dimensional continuum cover for unknown mean reversion and initial drift."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import chi2
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.uncertainty import whiten,box_radius,directional_box_lower,drift_rectangle_price_bound,project_interval


def main():
    m=Market()
    v,xi,rho=.04,.15,-.65
    ks=np.linspace(.4,6.,129)
    ds=np.linspace(.015,.04,65)
    centers=np.array([[(ks[i]+ks[i+1])/2,(ds[j]+ds[j+1])/2]
                      for i in range(len(ks)-1) for j in range(len(ds)-1)])
    params=lambda k,a:[v,k,v+a/k,xi,rho]
    kl,dl=np.meshgrid(ks[:-1],ds[:-1],indexing="ij")
    kh,dh=np.meshgrid(ks[1:],ds[1:],indexing="ij")
    lower=np.array([variance_swap(params(k,a)) for k,a in zip(kh.ravel(),dl.ravel())])
    upper=np.array([variance_swap(params(k,a)) for k,a in zip(kl.ravel(),dh.ravel())])
    centered=np.array([variance_swap(params(k,a)) for k,a in centers])
    truth=[(.61,.0185),(1.37,.023),(2.18,.035),(3.47,.028),(4.91,.037),(5.73,.020)]
    rng=np.random.default_rng(329552)
    out={}
    for label,mat in [("short",[.02,.08]),("spread",[.02,.25,1.,2.])]:
        k,t=np.meshgrid([90.,95.,100.,105.,110.],mat);k,t=k.ravel(),t.ravel()
        cov=.1**2*(.60*np.eye(len(k))+.40*(t[:,None]==t[None,:]))
        radius=np.sqrt(chi2.ppf(.95,len(k)))
        means=np.array([heston_calls(m,k,t,params(ka,a),320,650.) for ka,a in centers])
        # Small numerical diagnostic sample; not a deterministic quadrature certificate.
        check_ids=np.linspace(0,len(centers)-1,32,dtype=int)
        refined=np.array([heston_calls(m,k,t,params(*centers[i]),640,1000.) for i in check_ids])
        b=np.array([drift_rectangle_price_bound(params(ka,a),np.diff(ks)[0]/2,np.diff(ds)[0]/2,t,k,m.rate)
                    for ka,a in centers])+1e-5
        rad=box_radius(b,cov);wmeans=whiten(means,cov)
        records={method:[] for method in ["unbuffered_grid","directional_cells"]}
        for ka,a in truth:
            y=heston_calls(m,k,t,params(ka,a),640,1000.)
            w=variance_swap(params(ka,a))
            for obs in y+rng.multivariate_normal(np.zeros(len(k)),cov,100):
                d=np.linalg.norm(wmeans-whiten(obs,cov),axis=1)
                a_mask=d<=radius
                b_mask=(d<=radius+rad)&(directional_box_lower(obs,means,b,cov)<=radius)
                for method,interval in [
                    ("unbuffered_grid",project_interval(a_mask,centered)),
                    ("directional_cells",project_interval(b_mask,lower,upper))]:
                    records[method].append((bool(interval and interval[0]<=w<=interval[1]),
                                            interval is None,interval[1]-interval[0] if interval else None))
        out[label]={"median_cell_radius":float(np.median(rad)),
                    "refinement_sample_max":float(np.max(abs(refined-means[check_ids]))),
                    "methods":{method:dict(trials=len(rows),coverage=float(np.mean([r[0] for r in rows])),
                                     empty_fraction=float(np.mean([r[1] for r in rows])),
                                     mean_nonempty_width=float(np.mean([r[2] for r in rows if not r[1]])))
                               for method,rows in records.items()}}
        print(label,out[label],flush=True)
    report=dict(cells=len(centers),kappa_bounds=[float(ks[0]),float(ks[-1])],
                initial_drift_bounds=[float(ds[0]),float(ds[-1])],fixed_diffusion=[v,xi,rho],results=out)
    Path("results/joint_drift_confidence.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
