"""IMC ΔHf / ΔSf parity in the ORCHID paper house style: 2 x 2 framed cards, single column (89 mm).

Rows: ΔHf, ΔSf. Columns: in-sample fit, held-out binary systems (seed-0 out-of-fold predictions of GroupKFold by
system; the printed metrics are 3-seed means). Point density as accent-purple hexbins. Details go in the caption.
Run from the repository: python3 scripts/fig_imc_parity_paper.py
"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import style as st  # noqa: E402  (bundled figure settings)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

R = Path(__file__).resolve().parents[1]
pred = pd.read_csv(R / "oof_predictions.csv")
met = json.loads((R / "metrics.json").read_text())["main"]
CMAP = LinearSegmentedColormap.from_list("orchid_density", [st.FILL["accent"], "#B58FCB", st.ACCENT, "#3E1C55"])
SYM = {"H": r"$\Delta H_f$", "S": r"$\Delta S_f$"}
UNIT = {"H": "kJ per mole of atoms", "S": "J per mole of atoms per K"}
WIN = {"H": ((-135, 10), [-100, -50, 0], 10), "S": ((-25, 20), [-20, 0, 20], None)}
COLS = [("pred_in_sample", "in_sample", "in-sample fit"), ("pred_grouped_cv_seed0", "grouped_cv", "held-out systems")]

W, H = 89, 92
f = plt.figure(figsize=(W * st.MM, H * st.MM)); info = []
for r, tgt in enumerate(("H", "S")):
    (lo, hi), ticks, band = WIN[tgt]
    d = pred[pred.target == tgt]
    for c, (col, key, title) in enumerate(COLS):
        i = 2 * r + c
        x, y, w, h = 1 + c * 44, 47 - r * 46, 43, 44
        f.add_artist(FancyBboxPatch((x / W, y / H), w / W, h / H, boxstyle="round,pad=0,rounding_size=0.012",
                                    transform=f.transFigure, fc="white", ec=st.GREY_M, lw=0.5, zorder=-5))
        f.text((x + 1.5) / W, (y + h - 2.5) / H, "abcd"[i], fontsize=8, weight="bold", va="top")
        f.text((x + 5.5) / W, (y + h - 2.5) / H, f"{SYM[tgt]}, {title}", fontsize=7, weight="bold", color=st.ACCENT, va="top")
        f.text((x + 5.5) / W, (y + h - 6.6) / H, UNIT[tgt], fontsize=6, color=st.INK2, va="top")
        ax = f.add_axes([(x + 11) / W, (y + 7.5) / H, 27 / W, 27 / H]); ax.set_aspect("equal")
        xx = np.array([lo, hi])
        if band: ax.fill_between(xx, xx - band, xx + band, color=st.GREY_L, zorder=0, lw=0)
        ax.plot(xx, xx, color=st.INK2, lw=0.5, ls=(0, (3, 2)), zorder=3)
        ax.hexbin(d.actual.clip(lo, hi), d[col].clip(lo, hi), gridsize=28, extent=(lo, hi, lo, hi), cmap=CMAP,
                  norm=LogNorm(vmin=1, vmax=60), mincnt=1, linewidths=0, zorder=2, rasterized=True)
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_xticks(ticks); ax.set_yticks(ticks); ax.tick_params(labelsize=6)
        ax.set_xlabel("CALPHAD", fontsize=6.5, labelpad=1); ax.set_ylabel("Predicted", fontsize=6.5, labelpad=1)
        m = met[tgt][key]; g = (lambda k: m[k]["mean"]) if key == "grouped_cv" else (lambda k: m[k])
        ax.text(0.05, 0.95, f"R² = {g('R2'):.2f}", transform=ax.transAxes, fontsize=6.5, weight="bold", va="top")
        ax.text(0.05, 0.83, f"MAE = {g('MAE'):.1f}", transform=ax.transAxes, fontsize=6, color=st.INK2, va="top")
        out = int(((d.actual < lo) | (d.actual > hi) | (d[col] < lo) | (d[col] > hi)).sum())
        info.append({"panel": "abcd"[i], "target": tgt, "evaluation": key, "n": int(len(d)), "clipped_to_window": out,
                     "R2": g("R2"), "MAE": g("MAE")})
f.canvas.draw(); rend = f.canvas.get_renderer(); bb = f.bbox
for t in f.findobj(matplotlib.text.Text):
    if t.get_visible() and t.get_text():
        b = t.get_window_extent(rend)
        assert b.x0 >= -1 and b.y0 >= -1 and b.x1 <= bb.width + 1 and b.y1 <= bb.height + 1, t.get_text()
o = R / "figures"
f.savefig(o / "fig_imc_parity.pdf"); f.savefig(o / "fig_imc_parity.png", dpi=300)
(o / "fig_imc_parity.json").write_text(json.dumps({"style": "ORCHID_paper house style, 2x2 cards, hexbin density (log)",
                                                   "width_mm": W, "height_mm": H, "panels": info}, indent=1) + "\n")
print(o / "fig_imc_parity.png")
