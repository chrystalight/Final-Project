"""Optical sensitivity against dye concentration, from the 30 Nov dilution series (the calibration
used in the analysis). (a) Absorbance against dye concentration with a power-law fit A = k c^p
for each cell. (b) Sensitivity dA/dc from the fit, with the slope of each calibration segment.
Writes results/fig_sensitivity.png.
    python results/fig_sensitivity.py"""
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
paths = ia.default_calibration_paths()
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
cc = np.linspace(2, 55, 300)
for ch, name, col, mk in (("A1", "OA cell", ms.BLUE, "o"), ("A0", "ICA cell", ms.ORANGE, "s")):
    cal = ia.load_calibration(paths, ch)
    x, A = np.array(cal.xs) * 100, np.array(cal.As)
    m = x > 0
    p, lk = np.polyfit(np.log(x[m]), np.log(A[m]), 1)
    k = np.exp(lk)
    pred = k * x[m] ** p
    r2 = 1 - np.sum((A[m] - pred) ** 2) / np.sum((A[m] - A[m].mean()) ** 2)
    a1.plot(x, A, mk, color=col, mfc="none", label=f"{name} (calibration)")
    lo, hi = cc < x[m].min(), cc >= x[m].min()  # below the lowest calibration point the fit is extrapolated
    a1.plot(cc[hi], k * cc[hi] ** p, "-", color=col, lw=1.2, label=f"{name} fit: A = {k:.3f} c$^{{{p:.2f}}}$, R$^2$ = {r2:.2f}")
    a1.plot(cc[lo], k * cc[lo] ** p, ":", color=col, lw=1.2)
    sens = p * k * cc ** (p - 1)
    a2.plot(cc[hi], 1000 * sens[hi], "-", color=col, lw=1.2, label=f"{name} (from fit)")
    a2.plot(cc[lo], 1000 * sens[lo], ":", color=col, lw=1.2)
    seg = np.diff(A) / np.diff(x)
    a2.plot((x[:-1] + x[1:]) / 2, 1000 * seg, mk, color=col, mfc="none", label=f"{name} (between calibration points)")
    print(f"{name}: A = {k:.4f} c^{p:.2f} (R2 {r2:.3f}); sensitivity at 20% / at 5% = {(20 / 5) ** (p - 1):.2f}; "
          f"doubling c multiplies sensitivity by {2 ** (p - 1):.2f}; first segment {1000 * seg[0]:.1f}, "
          f"above 14% median {1000 * np.median(seg[x[:-1] >= 14]):.1f} (x1e-3 per %)")
a1.set_xlabel("Dye concentration (% of stock)")
a1.set_ylabel("Absorbance")
a1.set_xlim(0, 55)
a1.set_ylim(0, 0.3)
a1.legend(loc="lower right", fontsize=8)
a1.set_title("(a) Calibration")
for ax in (a1, a2):
    ax.axvspan(0, 6.67, color="0.92", zorder=0, lw=0)
a2.text(3.3, 23.5, "No calibration\npoints", ha="center", va="top", fontsize=8, color="0.4")
a2.set_xlabel("Dye concentration (% of stock)")
a2.set_ylabel("Sensitivity (10$^{-3}$ absorbance per % dye)")
a2.set_xlim(0, 55)
a2.set_ylim(0, 25)
a2.legend(loc="upper right", fontsize=8)
a2.set_title("(b) Sensitivity")
fig.tight_layout()
fig.savefig(HERE / "fig_sensitivity.png")
print("wrote results/fig_sensitivity.png")
