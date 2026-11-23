"""Plot the fixed-protocol benchmark using its saved summary."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    out=Path("results/confirmatory")
    result=json.loads((out/"summary.json").read_text())["metrics"]
    methods=list(result["12"])
    x=np.arange(len(methods))
    fig,axes=plt.subplots(1,3,figsize=(13,4.3),layout="constrained")
    for ax,metric,title in zip(axes,["asian_rmse","barrier_rmse","mean_common_holdout_rmse"],
                               ["Asian call","Down-and-out put","Vanilla holdout"]):
        for budget,offset,color in [("12",-.19,"#237C9E"),("18",.19,"#B87739")]:
            ax.bar(x+offset,[result[budget][m][metric] for m in methods],.36,label=budget+" quotes",color=color)
        ax.set_title(title,loc="left",fontweight="bold")
        ax.set_ylabel("RMSE ($)")
        ax.set_xticks(x,methods,rotation=40,ha="right")
        ax.spines["right"].set_visible(False);ax.spines["top"].set_visible(False)
        ax.grid(axis="y",alpha=.2);ax.set_axisbelow(True)
    axes[0].legend(frameon=False)
    fig.suptitle("Fresh synthetic replication · 30 common quote panels per budget",fontweight="bold")
    fig.savefig(out/"benchmark.png",dpi=160);plt.close(fig)


if __name__=="__main__":main()
