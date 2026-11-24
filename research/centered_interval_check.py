"""Benchmark centered interval derivative enclosures on five-dimensional boxes."""
import json
from pathlib import Path
import numpy as np
from hestonlab.interval_pricing import interval_call
from hestonlab.pricing import Market,heston_calls


def main():
    rng=np.random.default_rng(127439)
    out=[]
    for label,p,k,t,halfwidths in [
        ("moderate",np.array([.04,2.,.05,.45,-.65]),100.,.5,[1e-5,1e-4,1e-3,.005,.01]),
        ("high_vol",np.array([.06,.4,.025,.6,-.8]),75.,.25,[1e-3]),
        ("zero_corr",np.array([.04,2.,.04,.45,0.]),120.,2.,[1e-3])]:
        for fraction in halfwidths:
            width=np.maximum(abs(p),.1)*fraction
            # Use relative scaling for nonzero parameters; absolute scale for zero correlation.
            width=np.where(p!=0,abs(p)*fraction,width)
            lo,hi=p-width,p+width
            try:
                result=interval_call(Market(),k,t,list(zip(lo,hi)),tolerance=1e-4,dps=35,centered=True)
            except (ArithmeticError,ValueError) as exc:
                out.append(dict(case=label,fraction=fraction,success=False,reason=str(exc)))
                print(out[-1],flush=True);continue
            samples=np.array([float(heston_calls(Market(),k,t,q,512,1800.))
                              for q in rng.uniform(lo,hi,(80,5))])
            result.update(case=label,fraction=fraction,success=True,
                          improvement_factor=result["direct_width"]/result["width"],
                          sampled_price_span=float(np.ptp(samples)),
                          all_samples_inside=bool(np.all((samples>=result["lower"])&(samples<=result["upper"]))))
            out.append(result);print(label,fraction,result["direct_width"],result["width"],result["improvement_factor"],flush=True)
    Path("results/centered_interval_check.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":main()
