"""Explore fully five-dimensional interval pricing cells."""
import json
from pathlib import Path
import numpy as np
from hestonlab.interval_pricing import interval_call
from hestonlab.pricing import Market,heston_calls


def main():
    p=np.array([.04,2.,.05,.45,-.65])
    rng=np.random.default_rng(62631)
    results=[]
    for fraction in [.00001,.0001,.001]:
        width=np.abs(p)*fraction
        lo,hi=p-width,p+width
        box=list(zip(lo,hi))
        try:
            result=interval_call(Market(),100.,.5,box,tolerance=1e-4,dps=35)
        except ArithmeticError as exc:
            results.append(dict(relative_half_width=fraction,enclosed=False,reason=str(exc)))
            continue
        samples=[float(heston_calls(Market(),100.,.5,rng.uniform(lo,hi),512,1000.)) for _ in range(40)]
        result.update(relative_half_width=fraction,enclosed=True,random_sample_count=len(samples),
                      sample_span=float(max(samples)-min(samples)),
                      all_samples_inside=bool(all(result["lower"]<=x<=result["upper"] for x in samples)))
        results.append(result);print(result,flush=True)
    Path("results/interval_parameter_boxes.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":main()
