"""Report figure: OA pressure-sensor flow calibration (30 Nov timed volume collection).
(a) collected flow against sensor voltage with the least-squares fit; (b) fit residuals.
The ICA sensor uses this calibration with its own pump-off zero.
Minimal labels; title and caption go in the report.
    python results/pressure_calibration.py
Writes results/pressure_calibration.png."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import injection_analysis as ia  # noqa: E402

CSV = HERE.parent / "flow_calibration" / "flow_data" / "flow_calibration_summary_20261130-182626.csv"

V, Q = [], []
for r in csv.DictReader(open(CSV, newline="")):
    try:
        v, q = float(r["oa_mean_V"]), float(r["flow_mL_min"])
    except (TypeError, ValueError):
        continue
    V.append(v); Q.append(q)
fc = ia.FlowCalibration(V, Q)
V, Q = np.array(V), np.array(Q)

fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1.4, 1]})
vv = np.linspace(fc.v0, 3.09, 50)
a.plot(vv, fc.flow(vv), "-", color="0.2", lw=1.5, label="Linear fit")
a.plot(V, Q, "o", color="black", mfc="white", ms=6, mew=1.4, label="Measured")
a.set_xlabel("Pressure sensor output (V)")
a.set_ylabel("Flow (mL/min)")
a.set_xlim(2.455, 3.09)
a.set_ylim(0, 300)
a.legend(frameon=False, loc="upper left", fontsize=9)
a.set_title("(a)", loc="left", fontsize=11)

res = Q - fc.flow(V)
b.axhline(0, color="0.5", lw=1)
b.plot(Q, res, "o", color="black", mfc="white", ms=6, mew=1.4)
b.set_xlabel("Measured flow (mL/min)")
b.set_ylabel("Residual (mL/min)")
b.set_ylim(-30, 30)
b.set_title("(b)", loc="left", fontsize=11)
for ax in (a, b):
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "pressure_calibration.png", dpi=200)
print(fc.describe())
