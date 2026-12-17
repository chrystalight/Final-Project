"""Flow calibration figure: collected flow against pressure-sensor voltage for (a) the OA branch
(30 Nov) and (b) the ICA branch (16 Dec), each from timed volume collection, with the fitted
line Q = slope x (V - V0). Writes results/flow_calibration.png.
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
sys.path.insert(0, str(HERE))
import injection_analysis as ia  # noqa: E402
import matlab_style as ms  # noqa: E402

ms.use()
MU, L = 1.0e-3, 0.025          # water, Pa s; tap spacing, m
SENS = 1000.0                   # MPXV7002DP: about 1 V per kPa, i.e. 1 mV per Pa


def pa_per_mlmin(D):
    return 128 * MU * L / (math.pi * D ** 4) * 1e-6 / 60


def points(paths):
    V, Q = [], []
    for p in paths:
        for r in csv.DictReader(open(p, newline="")):
            try:
                v, q = float(r["oa_mean_V"]), float(r["flow_mL_min"])
            except (TypeError, ValueError):
                continue
            V.append(v); Q.append(q)
    return np.array(V), np.array(Q)


PANELS = (("(a) OA branch", ia.default_flow_calibration_paths(), ms.BLUE, True),
          ("(b) ICA branch", ia.default_ica_flow_calibration_paths(), ms.ORANGE, False))
fig, axs = plt.subplots(1, 2, figsize=(10, 4.0), sharey=True)
for ax, (name, paths, col, hp) in zip(axs, PANELS):
    fc = ia.load_flow_calibration(paths)
    V, Q = points(paths)
    vv = np.linspace(fc.v0, 3.12, 50)
    ax.plot(vv, fc.flow(vv), "-", color=col, lw=1.5,
            label=f"Fit: Q = {fc.slope:.0f}(V − {fc.v0:.3f})")
    ax.plot(V, Q, "o", color="black", mfc="white", ms=5.5, mew=1.2, label=f"Timed collection (n = {len(V)})")
    ax.text(0.97, 0.06, f"R² = {fc.r2:.3f}\nRSE = {fc.s:.1f} mL/min", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=9, bbox=dict(fc="white", ec="0.6", lw=0.5))
    ax.set_title(name, loc="left")
    ax.set_xlabel("Pressure sensor output (V)")
    ax.set_xlim(2.44, 3.12)
    ax.legend(loc="upper left", fontsize=8.5)
    print(name, fc.describe())
axs[0].set_ylabel("Collected flow (mL/min)")
axs[0].set_ylim(0, 300)
fig.tight_layout()
fig.savefig(HERE / "flow_calibration.png", dpi=200)
print("wrote results/flow_calibration.png")
