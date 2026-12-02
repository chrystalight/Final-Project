"""Primed vs unprimed, seen through the pump ripple on the OA pressure sensor (priming run 1,
2 Dec 11:49). Top: 4 s of the raw sensor signal (mean removed, same scale) with the pump off,
the pump on but air in the OA line, and the pump on with the line full of liquid. Bottom: the
ripple (sd over 1 s) through the run, with the demo GUI's 40 mV 'primed' line.
Writes results/primed_ripple.png.
    python results/primed_ripple.py"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE.parent / "injection_data" / "A1_inject_1mLdye_aim-Both_20261202-115432.csv",
                                newline="")))
t = np.array([float(r["time_s"]) for r in rows])
v = np.array([float(r["ads_A2_V"]) for r in rows])          # OA pressure sensor
PRIMED_MV = 40
SNIPS = (("pump off", 1.0, "#9aa5c4"), ("pump on, air in the line", 40.0, "#c0662b"),
         ("pump on, primed", 200.0, "#1f8a9a"))

fig = plt.figure(figsize=(10, 5.6))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.1], hspace=0.45, wspace=0.08)
for j, (lab, t0, c) in enumerate(SNIPS):
    ax = fig.add_subplot(gs[0, j])
    m = (t >= t0) & (t < t0 + 4)
    y = (v[m] - v[m].mean()) * 1000
    ax.plot(t[m] - t0, y, color=c, lw=1.2)
    ax.set_ylim(-450, 450)
    ax.set_title(f"{lab}\nripple {y.std():.0f} mV", fontsize=10, color=c)
    ax.set_xlabel("s")
    if j == 0:
        ax.set_ylabel("OA pressure signal\n(mV, mean removed)")
    else:
        ax.set_yticklabels([])
    ax.spines[["top", "right"]].set_visible(False)

ax = fig.add_subplot(gs[1, :])
edges = np.arange(0, 235, 1.0)
rip = np.array([v[(t >= a) & (t < a + 1)].std() * 1000 for a in edges])
ax.fill_between(edges + 0.5, 0, rip, color="#1f8a9a", alpha=0.25)
ax.plot(edges + 0.5, rip, color="#1f8a9a", lw=1.8)
ax.axhline(PRIMED_MV, color="0.4", ls="--", lw=1)
for lab, t0, c in SNIPS:
    ax.axvspan(t0, t0 + 4, color=c, alpha=0.35)
ax.set_xlabel("time (s)")
ax.set_ylabel("OA ripple (mV)")
ax.set_xlim(0, 235)
ax.set_ylim(0, None)
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(HERE / "primed_ripple.png", dpi=160, bbox_inches="tight")
print("wrote results/primed_ripple.png")
