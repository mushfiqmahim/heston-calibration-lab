"""Visualize analytic bounds versus numerical price differences."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    out=Path("results")
    data=json.loads((out/"short_maturity.json").read_text())
    rows=data["rows"]
    days=365*np.array([r["maturity"] for r in rows])
    fig,axes=plt.subplots(1,2,figsize=(10.5,4.3),layout="constrained")
    ax=axes[0]
    for key,name,style in [
        ("max_price_disagreement","Numerical price gap","o-"),
        ("max_theoretical_bound","Global coupling bound","--"),
        ("max_stopped_bound","Stopped coupling bound","s-")]:
        ax.loglog(days,[r[key] for r in rows],style,label=name)
    ax.set(xlabel="Maturity (days)",ylabel="Maximum option price gap ($)",
           title="Matched variance drift")
    ax.axhline(data["quote_noise_sd"],color="gray",linestyle=":",label="Quote noise SD")
    ax.legend(fontsize=8,frameon=False)
    ax=axes[1]
    gap=data["target_gap"]
    ax.semilogx(days,[2*r["exact_gaussian_risk_lower"]/gap for r in rows],"s-",label="Analytic lower bound")
    ax.semilogx(days,[2*r["numerical_absolute_risk_lower"]/gap for r in rows],"o--",label="Numerical Pinsker estimate")
    ax.set(xlabel="Maturity (days)",ylabel="Fraction of full two-model ambiguity",
           title="One-year variance estimation",ylim=(-.03,1.04))
    ax.legend(fontsize=8,frameon=False)
    for ax in axes:ax.spines[["top","right"]].set_visible(False);ax.grid(alpha=.18)
    fig.savefig(out/"short_maturity.png",dpi=160)


if __name__=="__main__":main()
