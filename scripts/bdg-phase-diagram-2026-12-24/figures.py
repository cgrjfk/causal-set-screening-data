#!/usr/bin/env python3
"""Phase-diagram figures: f(beta) branches + DeltaF(beta) zero crossing.

SUPERSEDED METHOD: the mu-umbrella DeltaF estimator was falsified (sign-unstable across runs); DeltaF values produced by this script are audit trail only and must not be cited quantitatively. See the 'Important correction' section of the repository README.
"""

if __name__ == "__main__" and any(a in ("-h", "--help") for a in __import__("sys").argv[1:]):
    print(__doc__)
    raise SystemExit(0)
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("FIGURE_OUT_DIR", HERE)
rows = json.load(open(os.path.join(HERE, "data", "scan_summary.json")))

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for ax, d in zip(axes, ("BDG2", "BDG4")):
    for N, mk in [(64, "o"), (96, "s"), (128, "^")]:
        for init, ls in [("empty", "-"), ("chain", "--")]:
            pts = sorted([r for r in rows if r["direction"] == d and r["N"] == N
                          and r["init"] == init], key=lambda r: r["beta"])
            ax.plot([max(p["beta"], 0.004) for p in pts], [p["f"] for p in pts],
                    mk + ls, ms=4, label=f"N={N} {init}")
    ax.set_xscale("log"); ax.set_xlabel(r"$\beta$"); ax.set_title(d)
    ax.grid(alpha=0.3); ax.axhline(0.45, color="gray", lw=0.8, ls=":")
axes[0].set_ylabel("ordering fraction f (branch mean)")
axes[0].legend(fontsize=7, ncol=2)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "causal-set-bdg-phase-diagram-f-beta.png"), dpi=150)
print("fig1 done")

mu_path = os.path.join(HERE, "data", "mu", "mu_analysis.json")
if os.path.exists(mu_path):
    res = [r for r in json.load(open(mu_path)) if "_correction" not in r]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, d in zip(axes, ("BDG2", "BDG4")):
        for N, mk in [(64, "o"), (96, "s"), (128, "^")]:
            pts = sorted([r for r in res if r["direction"] == d and r["N"] == N],
                         key=lambda r: r["beta"])
            xs = [p["beta"] for p in pts]
            ys = [p["branch"]["0.45"]["DeltaF"] / N**2 if p["branch"]["0.45"]["DeltaF"] is not None
                  else np.nan for p in pts]
            ax.plot(xs, ys, mk + "-", ms=5, label=f"N={N}")
        ax.axhline(0, color="gray", lw=0.8)
        ax.set_xlabel(r"$\beta$"); ax.set_title(d); ax.grid(alpha=0.3); ax.legend()
    axes[0].set_ylabel(r"$\Delta F/N^2$  ($F_{KR}-F_{dense}$)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "causal-set-bdg-phase-diagram-deltaF-beta.png"), dpi=150)
    print("fig2 done")
