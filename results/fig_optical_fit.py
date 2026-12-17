"""Report figure: optical cell calibration with the fitted stray-light model for each cell.
Absorbance A = log10(V0/V) against dye concentration (dilution series), with
    A = log10[(1 + s) / (10^(-b c) + s)],   s = I_S / I_T0,
fitted by least squares in absorbance.
    python results/fig_optical_fit.py
Writes results/fig_optical_fit.png."""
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
from calibration_gui import read_session  # noqa: E402

ms.use()
CELLS = (("A1", "(a) OA cell", ms.BLUE), ("A0", "(b) ICA cell", ms.ORANGE))
paths = ia.default_calibration_paths()
trials = []
for p in paths:
    trials += read_session(Path(p))[0]


def model(c, b, s):
    return np.log10((1 + s) / (10 ** (-b * c) + s))


def fit(c, A):
    # coarse-to-fine grid search (no scipy): b in %^-1, s = stray / transmitted
    b_lo, b_hi, s_lo, s_hi = 1e-3, 0.3, 0.0, 10.0
    for _ in range(6):
        B, S = np.meshgrid(np.linspace(b_lo, b_hi, 400), np.linspace(s_lo, s_hi, 400))
        err = ((model(c[None, None, :], B[..., None], S[..., None]) - A) ** 2).sum(-1)
        j = np.unravel_index(err.argmin(), err.shape)
        b, s = B[j], S[j]
        db, ds = (b_hi - b_lo) / 20, (s_hi - s_lo) / 20
        b_lo, b_hi, s_lo, s_hi = max(b - db, 1e-6), b + db, max(s - ds, 0.0), s + ds
    return b, s


fig, axs = plt.subplots(1, 2, figsize=(10, 4.0), sharey=True)
for ax, (ch, name, col) in zip(axs, CELLS):
    ts = sorted((t for t in trials if t["channel"] == ch and t["included"]), key=lambda t: t["fraction"])
    c = np.array([t["fraction"] for t in ts]) * 100
    v = np.array([t["mean"] for t in ts])
    v0 = v[c == 0].mean()
    A = np.log10(v0 / v)
    b, s = fit(c, A)
    r2 = 1 - np.sum((A - model(c, b, s)) ** 2) / np.sum((A - A.mean()) ** 2)
    share = s / (1 + s)
    cc = np.linspace(0, c.max() * 1.03, 400)
    amax = np.log10((1 + s) / s)
    ax.plot(cc, model(cc, b, s), "-", color=col, lw=1.5, label="Fit")
    ax.plot(c, A, "o", color="black", mfc="white", ms=5.5, mew=1.2, label="Measured")
    ax.set_title(name, loc="left")
    ax.text(0.97, 0.06, f"b = {b:.4f} per % dye\ns = {s:.2f}\n"
            f"R² = {r2:.3f}", transform=ax.transAxes, ha="right", va="bottom", fontsize=9,
            bbox=dict(fc="white", ec="0.6", lw=0.5))
    ax.set_xlabel("Dye concentration (% v/v)")
    ax.set_xlim(-1, c.max() * 1.03)
    print(f"{name}: b = {b:.5f} /%, s = {s:.3f} (stray share {share:.3f}), R2 = {r2:.4f}, "
          f"A_max = {amax:.3f}, measured A at {c.max():.1f}% = {A[-1]:.3f}")
axs[0].set_ylabel("Absorbance, log$_{10}$(V$_0$/V)")
axs[0].set_ylim(-0.01, 0.3)
axs[0].legend(loc="upper left", fontsize=9)
fig.tight_layout()
fig.savefig(HERE / "fig_optical_fit.png", dpi=200)
print("wrote results/fig_optical_fit.png")
