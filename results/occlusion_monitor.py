"""Can the pressure sensors tell that trial conditions changed? Priming run 1 (2 Dec, ending 11:54:32):
pump on at ~12 s, femoral outlet clamped at ~100 s (narrated), released before ~170 s.
A reference window (20-80 s) plays the expert's conditions; each branch's pressure drop is then
checked against a band around it. Same layout as condition_monitor.py.
Writes results/occlusion_monitor.png.
    python results/occlusion_monitor.py"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
FILE = HERE.parent / "injection_data" / "A1_inject_1mLdye_aim-Both_20261202-115432.csv"
V0 = 2.455                 # pump-off zero, both sensors (end of the 11:59 run); MPXV7002DP ~1 V/kPa
REF = (20.0, 80.0)         # reference window, s
T_END = 235.0              # before the tank was topped up
WIN = 2.0                  # s per point
TOL = 0.10                 # band: +-10% of the reference pressure drop (or 3 sd of the reference, if larger)

rows = list(csv.DictReader(open(FILE, newline="")))
col = lambda k: np.array([float(r[k]) for r in rows])
t = col("time_s")
sig = {"OA": (col("ads_A2_V") - V0) * 1000, "ICA": (col("ads_A3_V") - V0) * 1000}   # Pa

edges = np.arange(0, T_END, WIN)
tm = edges + WIN
ser = {k: np.array([v[(t >= a) & (t < a + WIN)].mean() for a in edges]) for k, v in sig.items()}
ref = (tm > REF[0]) & (tm <= REF[1])

fig, axs = plt.subplots(2, 1, figsize=(10, 5.6), sharex=True)
firsts = []
for ax, (k, c) in zip(axs, (("OA", "#1f8a9a"), ("ICA", "#7a3db8"))):
    y = ser[k]
    y0 = np.median(y[ref])
    tol = max(TOL * abs(y0), 3 * np.std(y[ref]))
    f = (np.abs(y - y0) > tol) & (tm > REF[1])
    ax.axvspan(*REF, color="#dfe8f5", zorder=0)
    ax.fill_between([REF[0], tm[-1]], y0 - tol, y0 + tol, color="0.9", zorder=0)
    ax.axhline(y0, color="0.5", lw=0.8, ls="--")
    ax.plot(tm, y, color=c, lw=2)
    ax.plot(tm[f], y[f], "o", color="#b03a2e", ms=4)
    ax.set_ylabel(f"{k} pressure drop (Pa)")
    ax.spines[["top", "right"]].set_visible(False)
    first = tm[np.argmax(f)] if f.any() else None
    firsts.append(first)
    print(f"{k}: reference {y0:.0f} Pa, band +-{tol:.0f} Pa, first flag at {first} s")
tf = min(x for x in firsts if x is not None)
for ax in axs:
    ax.axvline(tf, color="#b03a2e", lw=1.2)
axs[1].set_xlabel("time (s)")
fig.tight_layout()
fig.savefig(HERE / "occlusion_monitor.png", dpi=160)
print(f"any flag at {tf} s (femoral clamped at ~100 s, narrated)")
print("wrote results/occlusion_monitor.png")
