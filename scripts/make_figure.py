"""2x2 scatter parity figure: rows dHf, dSf; columns in-sample
(full fit) and held-out systems (GroupKFold by system, seed 0)."""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

plt.rcParams.update({"font.family": "DejaVu Sans"})
P = pd.read_csv("oof_predictions.csv", keep_default_na=False, na_values=[""])
M = json.load(open("metrics.json"))["main"]

SPEC = {
    "H": dict(color="#3679b5", lim=(-150, 25), ticks=[-150, -100, -50, 0],
              sym=r"$\Delta H_\mathrm{f}$", unit=r"kJ mol-atom$^{-1}$"),
    "S": dict(color="#cf5c4d", lim=(-25, 20), ticks=[-20, -10, 0, 10, 20],
              yticks=list(range(-25, 21, 5)), sym=r"$\Delta S_\mathrm{f}$", unit=r"J mol-atom$^{-1}$ K$^{-1}$"),
}

fig, axes = plt.subplots(2, 2, figsize=(12.4, 12.0), constrained_layout=True, facecolor="white")
clipped = {}
for i, t in enumerate(("H", "S")):
    d = P[P.target == t]
    s = SPEC[t]
    lo, hi = s["lim"]
    # Points outside the plotted limits are counted in each panel
    clipped[t] = (lo, hi)
    for j, (col, title, key) in enumerate((
            ("pred_in_sample", "In-sample (full fit)", "in_sample"),
            ("pred_grouped_cv_seed0", "Held-out systems (grouped CV)", "grouped_cv"))):
        ax = axes[i, j]
        ax.scatter(d.actual, d[col], s=25, alpha=0.48, color=s["color"], edgecolors="none")
        ax.plot([lo, hi], [lo, hi], ls="--", color="black", lw=2.2)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        ax.set_xticks([v for v in s["ticks"] if lo <= v <= hi])
        ax.set_yticks(s.get("yticks", s["ticks"]))
        n_out = int(((d.actual < lo) | (d.actual > hi) | (d[col] < lo) | (d[col] > hi)).sum())
        ax.grid(color="#d9d9d9", lw=0.8, alpha=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=15)
        ax.set_title(f"{title}: {s['sym']}", fontsize=19)
        ax.set_xlabel(f"CALPHAD {s['sym']} at 298.15 K ({s['unit']})", fontsize=15)
        ax.set_ylabel(f"Predicted {s['sym']} ({s['unit']})", fontsize=15)
        m = M[t][key]
        if key == "in_sample":
            txt = f"$R^2$ = {m['R2']:.3f}\nRMSE = {m['RMSE']:.2f}\nMAE = {m['MAE']:.2f}\nn = {m['n']}"
        else:
            txt = (f"$R^2$ = {m['R2']['mean']:.3f} ± {m['R2']['sd']:.3f}\n"
                   f"RMSE = {m['RMSE']['mean']:.2f} ± {m['RMSE']['sd']:.2f}\n"
                   f"MAE = {m['MAE']['mean']:.2f} ± {m['MAE']['sd']:.2f}\n"
                   f"n = {m['n']}, {M[t]['cohort']['systems']} systems\n(5-fold, 3 seeds)")
        if n_out:
            txt += f"\n{n_out} point{'s' if n_out > 1 else ''} outside axes"
        ax.text(0.04, 0.96, txt, transform=ax.transAxes, va="top", ha="left", fontsize=14,
                bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#bbbbbb", alpha=0.9))
fig.savefig("figures/imc_parity_insample_vs_grouped.pdf")
fig.savefig("figures/imc_parity_insample_vs_grouped.png", dpi=200)
print("axis limits used:", clipped)
