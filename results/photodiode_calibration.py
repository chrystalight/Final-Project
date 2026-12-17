"""Report figure: dye concentration against raw OPT101 voltage for both cells, with the calibration
curve used in the analysis (piecewise linear in absorbance, A = log10(V0/V), mapped back to volts).
Minimal labels; title and caption go in the report.
    python results/photodiode_calibration.py
Writes results/photodiode_calibration.png."""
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

CELLS = (("A1", "(a) OA cell"), ("A0", "(b) ICA cell"))
paths = ia.default_calibration_paths()
trials = []
for p in paths:
    trials += read_session(Path(p))[0]

fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for ax, (ch, name) in zip(axs, CELLS):
    ts = sorted((t for t in trials if t["channel"] == ch and t["included"]), key=lambda t: t["fraction"])
    x = np.array([t["fraction"] for t in ts]) * 100
    v = np.array([t["mean"] for t in ts])
    sd = np.array([t["std"] for t in ts])
    v0 = v[x == 0].mean()
    cal = ia.load_calibration(paths, ch)
    xx = np.linspace(0, cal.max_fraction, 400)
    aa = np.interp(xx, cal.xs, cal.As)
    ax.plot(v0 * 10 ** (-aa), xx * 100, "-", color="0.35", lw=1.4, label="Calibration")
    ax.plot(v, x, "o", color="black", mfc="white", ms=6, mew=1.4, label="Measured")
    ax.set_title(name, loc="left", fontsize=11)
    ax.set_xlabel("Photodiode output (V)")
    pad = 0.06 * (v0 - v.min())
    ax.set_xlim(v.min() - pad, v0 + pad)
    ax.spines[["top", "right"]].set_visible(False)
axs[0].set_ylabel("Dye concentration (% v/v)")
axs[0].set_ylim(-1.5, 56)
axs[1].legend(frameon=False, loc="upper right", fontsize=9)
fig.tight_layout()
fig.savefig(HERE / "photodiode_calibration.png", dpi=200)
print("wrote results/photodiode_calibration.png")
