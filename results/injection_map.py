"""Injection evaluation map: every 1 Dec injection placed by its two features,
  x = OA peak absorbance (did the dye reach the target?)
  y = ICA peak absorbance at the bolus, drift removed (how much refluxed?),
with the expert-set limits (the 22:36 OA injection, starred): a hit needs 1/3 of the expert's
OA peak, and the ICA reflux must stay under the expert's.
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
LIM = float(rows[0]["reflux_limit"])
EXP_PEAK = next(float(r["oa_peak_A"]) for r in rows if r["expert"] == "1")
THR = 1 / 3            # a hit needs at least 1/3 of the expert's OA peak (as in demo_gui.py)
FLOOR = 1e-3
XFLOOR = 0.01
# Catheter advanced past the OA = simulated novice; aimed at the OA or at both = simulated expert
STYLE = {"OA": ("#1f8a9a", "Simulated Expert"), "Both": ("#1f8a9a", "Simulated Expert"),
         "ICA": ("#7a3db8", "Simulated Novice")}

fig, ax = plt.subplots(figsize=(8.5, 5.6))
# regions: missed the OA (red), reached it but refluxed more than the expert (amber), good (green)
ax.axvspan(XFLOOR * 0.5, THR, color="#f7dcd9", zorder=0)
ax.fill_between([THR, 5], LIM, 10, color="#fbe9cc", zorder=0)
ax.fill_between([THR, 5], FLOOR * 0.8, LIM, color="#dff2e3", zorder=0)
ax.axvline(THR, color="0.35", ls="--", lw=1.2)
ax.axhline(LIM, color="#1e7b3a", ls=":", lw=2)
for r in rows:
    c, lab = STYLE[r["aim"]]
    x = max(float(r["oa_peak_A"]) / EXP_PEAK, XFLOOR * 1.2)
    y = max(float(r["ica_reflux_A"]), FLOOR * 1.2)
    healthy = r["ica_gain_mode"] == "normal"
    if r["expert"] == "1":
        ax.plot(x, y, marker="*", ms=22, color=c, mec="black", mew=1.2, zorder=4)
        continue
    ax.plot(x, y, "o", ms=11, color=c if healthy else "white", mec=c, mew=2.2, zorder=3)
for aim in ("OA", "ICA"):
    c, lab = STYLE[aim]
    ax.plot([], [], "o", ms=11, color=c, mec=c, mew=2.2, label=lab)
ax.plot([], [], "o", ms=11, color="white", mec="0.4", mew=2.2, label="ICA cell unreliable (low gain)")
ax.plot([], [], "*", ms=16, color="#1f8a9a", mec="black", mew=1.2, label="Benchmarking Expert")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(XFLOOR, 5)
ax.set_ylim(FLOOR, 2.5)
ax.set_xlabel("OA peak ÷ expert's OA peak  (dye reached the target)")
ax.set_ylabel("ICA peak absorbance  (reflux)")
ax.legend(frameon=False, fontsize=9, loc="upper right")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "injection_map.png", dpi=160)
good = sum(r["verdict"] == "good" for r in rows)
print(f"{len(rows)} injections; hit = OA peak >= {THR:.2f} x expert ({THR * EXP_PEAK:.3f}), reflux limit {LIM:.4f}")
print("wrote results/injection_map.png")
