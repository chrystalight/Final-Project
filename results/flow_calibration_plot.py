"""Flow calibration figure: collected flow against OA pressure-sensor voltage (30 Nov timed
volume collection), with the fitted line the analysis uses and the Hagen-Poiseuille prediction
for the designed and as-printed bore. Writes results/flow_calibration.png.
    python results/flow_calibration_plot.py"""
import csv
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import injection_analysis as ia  # noqa: E402

paths = ia.default_flow_calibration_paths()
fc = ia.load_flow_calibration(paths)
V, Q = [], []
for p in paths:
    for r in csv.DictReader(open(p, newline="")):
        try:
            v, q = float(r["oa_mean_V"]), float(r["flow_mL_min"])
        except (TypeError, ValueError):
            continue
        V.append(v); Q.append(q)
V, Q = np.array(V), np.array(Q)

MU, L = 1.0e-3, 0.025          # water, Pa s; tap spacing, m
def pa_per_mlmin(D):
    return 128 * MU * L / (math.pi * D ** 4) * 1e-6 / 60
SENS = 1000.0                   # MPXV7002DP: about 1 V per kPa, i.e. 1 mV per Pa

fig, ax = plt.subplots(figsize=(7.2, 4.8))
ax.plot(V, Q, "o", color="#0b1f4b", ms=8, mfc="white", mew=2, zorder=3, label=f"timed collections (n = {len(V)})")
vv = np.linspace(fc.v0, max(V.max(), fc.v0) + 0.05, 50)
ax.plot(vv, fc.flow(vv), color="#0b1f4b", lw=2,
        label=f"fit: Q = {fc.slope:.0f}·(V − {fc.v0:.3f}), R² = {fc.r2:.3f}")
for D, ls, lab in ((1.66e-3, "--", "Hagen–Poiseuille, as-printed bore 1.66 mm"),
                   (2.00e-3, ":", "Hagen–Poiseuille, designed bore 2.00 mm")):
    k = 1 / (pa_per_mlmin(D) / SENS)   # mL/min per V
    ax.plot(vv, k * (vv - fc.v0), ls, color="#c0662b", lw=1.6, label=lab)
ax.set_xlabel("OA pressure sensor (V)")
ax.set_ylabel("collected flow (mL/min)")
ax.set_ylim(0, max(Q.max() * 1.15, 50))
ax.set_xlim(fc.v0 - 0.02, vv[-1])
ax.legend(fontsize=8.5, frameon=False, loc="upper left")
ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Flow calibration: timed volume collection, 30 Nov", loc="left", fontsize=12, fontweight="bold")
fig.tight_layout()
fig.savefig(HERE / "flow_calibration.png", dpi=160)
print(fc.describe())
print("wrote results/flow_calibration.png")
