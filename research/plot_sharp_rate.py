import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    out=Path("results")
    with (out/"sharp_rate.csv").open() as f:rows=list(csv.DictReader(f))
    fig,ax=plt.subplots(figsize=(7.4,4.7),layout="constrained")
    for name,color,order in [("correlated","#246C93",2.),("uncorrelated","#C17C39",2.5)]:
        r=[x for x in rows if x["regime"]==name]
        t=np.array([float(x["maturity_days"]) for x in r])
        gap=np.array([float(x["max_vanilla_gap"]) for x in r])
        ax.loglog(t,gap,"o-",color=color,label=name.capitalize())
        ax.loglog(t,gap[0]*(t/t[0])**order,"--",color=color,alpha=.65,label=f"Reference slope {order:g}")
    ax.set(xlabel="Maturity (days)",ylabel="Maximum observed vanilla price gap ($)",
           title="Matched-drift Heston: sharp short-maturity rates")
    ax.grid(alpha=.2);ax.legend(frameon=False)
    ax.spines[["top","right"]].set_visible(False)
    fig.savefig(out/"sharp_rate.png",dpi=160);plt.close(fig)


if __name__=="__main__":main()
