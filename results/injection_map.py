"""Injection evaluation map: every 1 Dec injection placed by its two features,
  x = OA peak absorbance (did the dye reach the target?)
  y = ICA peak absorbance at the bolus, drift removed (how much refluxed?),
with the OA threshold and the expert's reflux limit (the 22:36 OA injection, starred).
Good = right of the OA line and below the expert's line. Hollow = ICA cell in low-gain/dead mode,
so its reflux reading isn't trustworthy. Reads results/injection_features.csv (make_figures.py).
Writes results/injection_map.png.
    python results/injection_map.py"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "injection_features.csv", newline="")))
THR, LIM = float(rows[0]["oa_threshold"]), float(rows[0]["reflux_limit"])
FLOOR = 1e-3
STYLE = {"OA": ("#1f8a9a", "aimed at the OA"), "Both": ("#c0662b", "aimed at both branches"),
         "ICA": ("#7a3db8", "advanced past the OA")}

fig, ax = plt.subplots(figsize=(8.5, 5.6))
ax.fill_between([THR, 1.0], FLOOR * 0.8, LIM, color="#dff2e3", zorder=0)
ax.axvline(THR, color="0.35", ls="--", lw=1.2)
ax.axhline(LIM, color="#1e7b3a", ls=":", lw=2)
for r in rows:
    c, lab = STYLE[r["aim"]]
    x = max(float(r["oa_peak_A"]), FLOOR * 1.2)
    y = max(float(r["ica_reflux_A"]), FLOOR * 1.2)
    healthy = r["ica_gain_mode"] == "normal"
    if r["expert"] == "1":
        ax.plot(x, y, marker="*", ms=22, color=c, mec="black", mew=1.2, zorder=4)
        continue
    ax.plot(x, y, "o", ms=11, color=c if healthy else "white", mec=c, mew=2.2, zorder=3)
for aim in ("OA", "Both", "ICA"):
    c, lab = STYLE[aim]
    ax.plot([], [], "o", ms=11, color=c, mec=c, mew=2.2, label=lab)
ax.plot([], [], "o", ms=11, color="white", mec="0.4", mew=2.2, label="ICA cell unreliable (low gain)")
ax.plot([], [], "*", ms=16, color="#1f8a9a", mec="black", mew=1.2, label="expert's injection (sets the limit)")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(FLOOR, 0.6)
ax.set_ylim(FLOOR, 2.5)
ax.set_xlabel("OA peak absorbance  (dye reached the target)")
ax.set_ylabel("ICA peak absorbance  (reflux)")
ax.legend(frameon=False, fontsize=9, loc="upper right")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "injection_map.png", dpi=160)
good = sum(r["verdict"] == "good" for r in rows)
print(f"{len(rows)} injections; OA threshold {THR:.3f}, reflux limit {LIM:.4f}; good {good}")
print("wrote results/injection_map.png")
