"""Report figure: a plain exponential decay (Beer-Lambert, V = V0 * exp(-b c)) least-squares fitted
to each cell's dilution series, against the measured points. Same axes as photodiode_calibration.png.
Minimal labels; title and caption go in the report.
    python results/photodiode_exponential_fit.py
Writes results/photodiode_exponential_fit.png."""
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


def model(c, v0, b):
    return v0 * np.exp(-b * c)


def fit(c, v):
    """Least squares in volts. For a given b the best v0 is linear, so scan b finely."""
    best = None
    for b in np.linspace(1e-4, 0.3, 30000):
        e = np.exp(-b * c)
        v0 = (e @ v) / (e @ e)
        ss = np.sum((v - v0 * e) ** 2)
        if best is None or ss < best[0]:
            best = (ss, v0, b)
    return best[1], best[2]


fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for ax, (ch, name) in zip(axs, CELLS):
    ts = sorted((t for t in trials if t["channel"] == ch and t["included"]), key=lambda t: t["fraction"])
    x = np.array([t["fraction"] for t in ts]) * 100
    v = np.array([t["mean"] for t in ts])
    v0, b = fit(x, v)
    vfit = model(x, v0, b)
    ss = np.sum((v - vfit) ** 2)
    r2 = 1 - ss / np.sum((v - v.mean()) ** 2)
    # concentration error: invert the fit at each measured voltage
    c_pred = np.log(v0 / np.clip(v, 1e-6, None)) / b
    rms_c = np.sqrt(np.mean((c_pred - x) ** 2))
    print(f"{name}: V = {v0:.4f} exp(-{b:.5f} c) V, R2(V) = {r2:.3f}, RMS V {np.sqrt(ss / len(v)) * 1000:.1f} mV, "
          f"RMS conc error {rms_c:.1f} % v/v, max {np.abs(c_pred - x).max():.1f}")
    xx = np.linspace(0, 55, 400)
    ax.plot(model(xx, v0, b), xx, "-", color="0.35", lw=1.4, label="Exponential fit")
    ax.plot(v, x, "o", color="black", mfc="white", ms=6, mew=1.4, label="Measured")
    ax.set_title(name, loc="left", fontsize=11)
    ax.set_xlabel("Photodiode output (V)")
    pad = 0.06 * (v.max() - v.min())
    ax.set_xlim(v.min() - pad, v.max() + pad)
    ax.spines[["top", "right"]].set_visible(False)
axs[0].set_ylabel("Dye concentration (% v/v)")
axs[0].set_ylim(-1.5, 56)
axs[1].legend(frameon=False, loc="upper right", fontsize=9)
fig.tight_layout()
fig.savefig(HERE / "photodiode_exponential_fit.png", dpi=200)
