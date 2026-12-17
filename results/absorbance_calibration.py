"""Report figure: absorbance A = log10(V0/V) against dye concentration for both cells, with the
piecewise-linear calibration used in the analysis. Minimal labels; title and caption go in the report.
    python results/absorbance_calibration.py [N]
Writes results/absorbance_calibration.png, or with N, only the N lowest concentrations with a
least-squares line instead of the calibration, to results/absorbance_calibration_lowest{N}.png."""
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
N = int(sys.argv[1]) if len(sys.argv) > 1 else None
paths = ia.default_calibration_paths()
trials = []
for p in paths:
    trials += read_session(Path(p))[0]

fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for ax, (ch, name) in zip(axs, CELLS):
    ts = sorted((t for t in trials if t["channel"] == ch and t["included"]), key=lambda t: t["fraction"])
    x = np.array([t["fraction"] for t in ts]) * 100
    v = np.array([t["mean"] for t in ts])
    v0 = v[x == 0].mean()
    A = np.log10(v0 / v)
    cal = ia.load_calibration(paths, ch)
    cx, cA = np.array(cal.xs) * 100, np.array(cal.As)
    if N:
        keep = x <= np.unique(x)[N - 1]
        x, A = x[keep], A[keep]
        m, c = np.polyfit(x, A, 1)
        r2 = 1 - np.sum((A - (m * x + c)) ** 2) / np.sum((A - A.mean()) ** 2)
        print(f"{name}: A = {m:.5f} c + {c:.4f}, R2 = {r2:.3f}")
        xx = np.array([0, x.max()])
        ax.plot(xx, m * xx + c, "-", color="0.35", lw=1.4, label="Linear fit")
    else:
        ax.plot(cx, cA, "-", color="0.35", lw=1.4, label="Calibration")
    ax.plot(x, A, "o", color="black", mfc="white", ms=6, mew=1.4, label="Measured")
    ax.set_title(name, loc="left", fontsize=11)
    ax.set_xlabel("Dye concentration (% v/v)")
    ax.set_xlim(-0.04 * x.max(), x.max() * 1.05)
    ax.spines[["top", "right"]].set_visible(False)
    if not N: print(name, " ".join(f"{c:.1f}:{a:.4f}" for c, a in zip(x, A)), "| cal", list(zip(np.round(np.array(cal.xs) * 100, 1), np.round(cal.As, 4))))
axs[0].set_ylabel("Absorbance, log$_{10}$(V$_0$/V)")
axs[0].set_ylim(bottom=-0.01)
axs[1].legend(frameon=False, loc="lower right", fontsize=9)
fig.tight_layout()
fig.savefig(HERE / (f"absorbance_calibration_lowest{N}.png" if N else "absorbance_calibration.png"), dpi=200)
