"""Why we can't report dye mass: recovered / injected dye for every 1 Dec injection, per cell, as the
injection GUI computed it (flow x integral of concentration). Reads the latest analysis of each trace
in injection_data/injection_log_v3.csv. Writes results/recovery.png.
    python results/recovery_plot.py"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE.parent / "injection_data" / "injection_log_v3.csv", newline="")))
latest = {}
for r in rows:
    if "20261201" in r["trace"]:
        latest[(r["trace"], r["channel"])] = r

pts = {"ADS A1": [], "ADS A0": []}
neg_flow = {"ADS A1": 0, "ADS A0": 0}
for (tr, ch), r in latest.items():
    try:
        rec, q = float(r["recovery"]), float(r["mean_flow_mL_min"])
    except ValueError:
        try:
            if float(r["mean_flow_mL_min"]) < 0:
                neg_flow[ch] += 1
        except ValueError:
            pass
        continue
    if rec > 0:
        pts[ch].append((rec * 100, q))

fig, ax = plt.subplots(figsize=(7.5, 4.6))
rng = np.random.default_rng(1)
for i, (ch, name, col) in enumerate((("ADS A1", "OA cell", "#1f8a9a"), ("ADS A0", "ICA cell", "#7a3db8"))):
    rec = np.array([p[0] for p in pts[ch]])
    ax.scatter(i + rng.uniform(-0.12, 0.12, len(rec)), rec, s=55, color=col, alpha=0.8, zorder=3)
    lab = f"{name}\n{len(rec)} injections"
    if neg_flow[ch]:
        lab += f"\n(+{neg_flow[ch]} with negative flow)"
    ax.text(i, 0.11, lab, ha="center", va="top", fontsize=9)
    print(f"{name}: {len(rec)} injections, recovery {rec.min():.1f}% to {rec.max():.0f}%, median {np.median(rec):.0f}%; "
          f"{neg_flow[ch]} more had a negative mean flow")
ax.axhline(100, color="0.2", lw=1.2, ls="--")
ax.text(1.4, 130, "100%: one branch can't\nget more dye than\nwas injected", va="bottom", fontsize=9)
ax.set_yscale("log")
ax.set_ylim(0.02, 5000)
ax.set_xlim(-0.6, 2.1)
ax.set_xticks([])
ax.set_ylabel("dye recovered ÷ dye injected (%)")
ax.set_title("Recovered dye ranged from 0.2% to 2,700% of what was injected", loc="left", fontsize=12, fontweight="bold")
ax.spines[["top", "right", "bottom"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "recovery.png", dpi=160)
print("wrote results/recovery.png")
