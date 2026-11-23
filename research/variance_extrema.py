"""Deterministic variance-swap calibration uncertainty via constrained multistart."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.calibration import fit,encode,decode,jacobian


def main():
    rng=np.random.default_rng(11472)
    m=Market()
    p=[.04,2.,.05,.45,-.65]
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.25,.5,1.,2.]);k,t=k.ravel(),t.ravel()
    obs=heston_calls(m,k,t,p)+rng.normal(0.,.1,len(k))
    with Path("results/profile.csv").open() as f:profile=list(csv.DictReader(f))
    out={}
    for label,ids in [("sparse",np.where((t<=.5)&(abs(k-100)<=5))[0]),
                      ("full",np.arange(len(k)))]:
        sol=fit(m,k,t,obs,np.full(len(k),.1),[encode([.05,2.,.05,.5,-.5]),encode(p)],ids)
        def loss(x,nodes=160,cutoff=180.):
            residual=(heston_calls(m,k[ids],t[ids],decode(x),nodes,cutoff)-obs[ids])/.1
            return float(residual@residual)
        threshold=loss(sol.x)+3.84
        # Small numerical slack ensures refined quadrature remains feasible.
        working_threshold=threshold-.001
        def objective(x):return 100*variance_swap(decode(x),maturity=1.)
        starts=[sol.x]
        for row in profile:
            if row["design"]!=label:continue
            x=encode([float(row[n]) for n in ["v0","kappa","theta","xi","rho"]])
            if loss(x)<=working_threshold:starts.append(x)
        ranked=sorted(starts,key=objective)
        winners=[]
        for sign,initials in [(1,[ranked[0],sol.x,ranked[len(ranked)//2]]),
                             (-1,[ranked[-1],sol.x,ranked[len(ranked)//2]])]:
            candidates=list(initials)
            diagnostics=[]
            for init in initials:
                res=minimize(lambda x:sign*objective(x),init,method="SLSQP",
                             jac=lambda x:sign*jacobian(objective,x,step=1e-5),
                             bounds=[(0.,1.)]*5,
                             constraints=[{"type":"ineq","fun":lambda x:working_threshold-loss(x),
                                           "jac":lambda x:-jacobian(loss,x,step=1e-5)}],
                             options={"ftol":1e-10,"maxiter":200})
                ok=loss(res.x)<=working_threshold+1e-7
                diagnostics.append(dict(success=bool(res.success),feasible=bool(ok),
                                        iterations=int(res.nit),message=str(res.message)))
                if ok:candidates.append(res.x)
            winner=min(candidates,key=lambda x:sign*objective(x))
            winners.append(dict(variance=objective(winner)/100,params=decode(winner).tolist(),
                                loss=loss(winner),refined_loss=loss(winner,320,360.),
                                diagnostics=diagnostics))
        lo,hi=winners
        out[label]=dict(threshold=threshold,working_threshold=working_threshold,minimum=lo,maximum=hi,
                        refined_feasible=bool(max(lo["refined_loss"],hi["refined_loss"])<=threshold),
                        observed_width=hi["variance"]-lo["variance"],
                        volatility_equivalent_range=[np.sqrt(lo["variance"]),np.sqrt(hi["variance"])])
        print(label,out[label],flush=True)
    Path("results/variance_extrema.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":main()
