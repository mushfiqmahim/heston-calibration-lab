"""Compare Asian and discretely monitored barrier price uncertainty."""
import csv
import json
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market, barrier_payoffs


def main():
    result=Path("results")
    rng=np.random.default_rng(90117)
    z1,z2=[rng.standard_normal((64000,64)) for _ in range(2)]
    with (result/"profile.csv").open() as f:
        rows=list(csv.DictReader(f))
    summary={}
    for label in ["sparse","full"]:
        accepted=[r for r in rows if r["design"]==label and float(r["delta_loss"])<=3.84]
        payoffs=[]
        for row in accepted:
            p=np.array([float(row[key]) for key in ["v0","kappa","theta","xi","rho"]])
            payoffs.append(barrier_payoffs(Market(),p,z1,z2))
        values=np.array([p.mean() for p in payoffs])
        diff=payoffs[values.argmax()]-payoffs[values.argmin()]
        summary[label]={"price_range":[float(values.min()),float(values.max())],
                        "observed_width":float(diff.mean()),
                        "paired_mc_se":float(diff.std(ddof=1)/np.sqrt(len(diff)))}
    (result/"barrier_profile.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
