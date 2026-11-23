"""Search a five-dimensional near-calibration set for Asian price extrema."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from hestonlab.pricing import Market,heston_calls,asian_payoffs
from hestonlab.calibration import fit,encode,decode,jacobian


def main():
    rng=np.random.default_rng(11472)
    m=Market()
    p=[.04,2.,.05,.45,-.65]
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.25,.5,1.,2.]);k,t=k.ravel(),t.ravel()
    obs=heston_calls(m,k,t,p)+rng.normal(0.,.1,len(k))
    simulation=np.random.default_rng(98341)
    z1,z2=[simulation.standard_normal((3500,64)) for _ in range(2)]
    e1,e2=[simulation.standard_normal((48000,64)) for _ in range(2)]
    with Path("results/profile.csv").open() as f:
        profile=list(csv.DictReader(f))
    out={}
    for label,ids in [("sparse",np.where((t<=.5)&(abs(k-100)<=5))[0]),
                      ("full",np.arange(len(k)))]:
        sol=fit(m,k,t,obs,np.full(len(k),.1),[encode([.05,2.,.05,.5,-.5]),encode(p)],ids)
        def loss(x):
            r=(heston_calls(m,k[ids],t[ids],decode(x))-obs[ids])/.1
            return float(r@r)
        threshold=loss(sol.x)+3.84
        def value(x):
            return float(asian_payoffs(m,decode(x),z1,z2).mean())
        feasible=[sol.x]
        for row in profile:
            if row["design"]!=label:continue
            x=encode([float(row[n]) for n in ["v0","kappa","theta","xi","rho"]])
            if loss(x)<=threshold+1e-8:
                feasible.append(x)
        ranked=sorted(feasible,key=value)
        records=[]
        for sign,initials in [(1,[ranked[0],sol.x]),(-1,[ranked[-1],sol.x])]:
            candidates=list(initials)
            diagnostics=[]
            for x in initials:
                result=minimize(lambda y:sign*value(y),x,method="SLSQP",
                    jac=lambda y:sign*jacobian(value,y),
                    bounds=[(0,1)]*5,
                    constraints=[{"type":"ineq","fun":lambda y:threshold-loss(y),
                                  "jac":lambda y:-jacobian(loss,y)}],
                    options={"maxiter":80,"ftol":1e-9})
                verified=bool(loss(result.x)<=threshold+1e-6)
                diagnostics.append({"success":bool(result.success),"feasible":verified,
                                    "iterations":int(result.nit),"message":str(result.message)})
                if verified:candidates.append(result.x)
            winner=min(candidates,key=lambda x:sign*value(x))
            records.append((winner,diagnostics))
        lo,hi=[x[0] for x in records]
        low,high=[asian_payoffs(m,decode(x),e1,e2) for x in [lo,hi]]
        diff=high-low
        out[label]={"threshold":threshold,"loss_min":loss(sol.x),
                    "min_params":decode(lo).tolist(),"max_params":decode(hi).tolist(),
                    "min_loss":loss(lo),"max_loss":loss(hi),
                    "evaluation_prices":[float(low.mean()),float(high.mean())],
                    "observed_difference":float(diff.mean()),
                    "paired_mc_se":float(diff.std(ddof=1)/np.sqrt(len(diff))),
                    "solver_diagnostics":[d for _,d in records]}
        print(label,out[label],flush=True)
    Path("results/nonlinear_extrema.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    main()
