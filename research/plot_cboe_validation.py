"""Plot aggregate diagnostics only; no individual market quotes."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    out=Path("results")
    fits=[json.loads((out/name).read_text()) for name in ["cboe_sample.json","cboe_modern_sample.json"]]
    budget=json.loads((out/"cboe_equal_budget.json").read_text())
    fig,axes=plt.subplots(1,2,figsize=(10.5,4.4),layout="constrained")
    for ax,sample,comp in zip(axes,fits,budget):
        result=sample["analysis"]["models"]
        names=["Short Heston","Same-count spread","Full Heston","Flat-vol BS"]
        data=[result["short"]["common_holdout"]["index_point_rmse"],
              comp["spread_mean_holdout_rmse"],result["full"]["common_holdout"]["index_point_rmse"],
              result["bs_term_structure"]["common_holdout"]["index_point_rmse"]]
        colors=["#B77740","#267C9C","#246389","#A4AAB1"]
        bars=ax.bar(np.arange(4),data,color=colors)
        ax.set_xticks(range(4),names,rotation=23,ha="right")
        ax.set_yscale("log");ax.set_ylabel("Common holdout RMSE (index points)")
        ax.set_title(sample["source"]["quote_date"],loc="left",fontweight="bold")
        ax.bar_label(bars,labels=[f"{x:.2f}" for x in data],padding=3,fontsize=9)
        ax.set_ylim(.7,max(data)*1.65)
        ax.grid(axis="y",alpha=.2);ax.set_axisbelow(True)
        ax.spines[["right","top"]].set_visible(False)
    fig.suptitle("Cboe demonstration snapshots • locked held-out strikes",fontweight="bold")
    fig.savefig(out/"cboe_validation.png",dpi=160)


if __name__=="__main__":main()
