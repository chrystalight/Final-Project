"""Optical calibration figure: absorbance against dye fraction for both OPT101 cells, from the
30 Nov dilution series the analysis uses (injection_analysis.DEFAULT_CAL_DIR), with the
monotonic piecewise-linear curve the analysis inverts. Writes results/optical_calibration.png.
    python results/optical_calibration.py"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import injection_analysis as ia  # noqa: E402
from calibration_gui import read_session  # noqa: E402

paths = ia.default_calibration_paths()
print("calibration files:", *[p.name for p in paths])
CELLS = (("A1", "OA cell (A1)", "#d10f58"), ("A0", "ICA cell (A0)", "#2457d6"))

fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), sharey=False)
for ax, (ch, name, col) in zip(axs, CELLS):
    trials = []
    for p in paths:
        ts, _ = read_session(Path(p))
        trials += [t for t in ts if t["channel"] == ch and t["A"] is not None and t["included"]]
    cal = ia.load_calibration(paths, ch)
    x = np.array([t["fraction"] for t in trials]) * 100
    a = np.array([t["A"] for t in trials])
    px, pa = zip(*cal.points)
    ax.plot(np.array(px) * 100, pa, "o", color=col, ms=8, mfc="white", mew=2, zorder=3,
            label=f"measured, known mixtures ({len(a)} levels)")
    ax.plot(np.array(cal.xs) * 100, cal.As, "-", color=col, lw=2, label="calibration curve used (piecewise linear)")
    # low-concentration slope: Beer-Lambert's linear region
    s0 = (cal.As[1] - cal.As[0]) / (cal.xs[1] - cal.xs[0])
    xx = np.linspace(0, cal.xs[min(3, len(cal.xs) - 1)] * 100, 2)
    ax.plot(xx, s0 * xx / 100, ":", color="0.4", lw=1.2, label="initial slope (linear Beer–Lambert)")
    ax.set_title(f"{name}: {len(cal.points)} levels, up to {cal.max_fraction * 100:.0f}% dye"
                 + (f", σA = {cal.sigma_A:.3f}" if cal.sigma_A else ""), loc="left", fontsize=11)
    ax.set_xlabel("dye fraction (% straight dye by volume)")
    ax.set_ylabel("absorbance A = log₁₀(I₀/I)")
    ax.set_xlim(left=0); ax.set_ylim(bottom=0)
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    print(f"{name}: {cal.describe()}; initial slope {s0 / 100:.4f} A per % dye")
fig.suptitle("Optical calibration: static dilution series, 30 Nov", x=0.01, ha="left", fontsize=13, fontweight="bold")
fig.tight_layout()
fig.savefig(HERE / "optical_calibration.png", dpi=160)
print("wrote results/optical_calibration.png")
