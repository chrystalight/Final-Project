"""Dye concentration against raw OPT101 output for both cells (the inverse view: volts in, % dye out), from the 30 Nov dilution series
(the same fills the calibration curve is built from). Error bars: ±2 SD of the voltage within
each ~42 s static fill. Dashed: pure Beer–Lambert through I0 and the first dye level,
V = I0·10^(−k·x). Dotted: Beer–Lambert plus a fraction s of light that never passes through
the dye (stray light), V = I0·[(1−s)·10^(−k·x) + s], fitted to all levels.
Writes results/optical_raw_volts.png.
    python results/optical_raw_volts.py"""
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

CELLS = (("A1", "OA cell (A1)", "#1f8a9a"), ("A0", "ICA cell (A0)", "#7a3db8"))
trials = []
for p in ia.default_calibration_paths():
    trials += read_session(Path(p))[0]

fig, axs = plt.subplots(1, 2, figsize=(12, 5.4))
for ax, (ch, name, col) in zip(axs, CELLS):
    ts = sorted((t for t in trials if t["channel"] == ch and t["included"]), key=lambda t: t["fraction"])
    x = np.array([t["fraction"] for t in ts])
    v = np.array([t["mean"] for t in ts])
    sd = np.array([t["std"] for t in ts])
    i0 = v[0]
    ax.errorbar(v, x * 100, xerr=2 * sd, fmt="o-", color=col, ms=7, mfc="white", mew=2, lw=1.6,
                capsize=3, label="measured (mean ± 2 SD in the fill)")
    xx = np.linspace(0, x.max(), 300)
    k1 = np.log10(i0 / v[1]) / x[1]                      # Beer–Lambert from the first dye level
    ax.plot(i0 * 10 ** (-k1 * xx), xx * 100, "--", color="0.45", lw=1.2,
            label="pure Beer–Lambert")
    model = lambda xs, k, s: i0 * ((1 - s) * 10 ** (-k * xs) + s)  # noqa: E731
    # least squares over a fine grid (no scipy here): s in [0, 0.99], k up to 5x the first-level k
    S, K = np.meshgrid(np.linspace(0, 0.99, 991), np.linspace(0.01, 5 * k1, 1500))
    err = ((i0 * ((1 - S[..., None]) * 10 ** (-K[..., None] * x) + S[..., None]) - v) ** 2).sum(-1)
    j = np.unravel_index(err.argmin(), err.shape)
    k, s = K[j], S[j]
    rms = np.sqrt(np.mean((model(x, k, s) - v) ** 2))
    ax.plot(model(xx, k, s), xx * 100, ":", color="#b03a2e", lw=1.8,
            label=f"+ stray light: {s:.0%} misses the dye (RMS {rms * 1000:.0f} mV)")
    ax.axvline(i0 * s, color="#b03a2e", lw=0.8, alpha=0.4)
    ax.axhspan(0, x[1] * 100, color="0.92", zorder=0)
    ax.text(i0 * 0.03, x[1] * 50, "no calibration levels here", ha="left", va="center", fontsize=8,
            color="0.4")
    ax.set_title(f"{name}: I₀ = {i0:.3f} V clear, {v[-1]:.3f} V at {x[-1]:.0%} dye", loc="left", fontsize=11)
    ax.set_xlabel("OPT101 output (V)")
    ax.set_ylabel("dye concentration (% straight dye by volume)")
    ax.set_ylim(0, x.max() * 100 * 1.03)
    ax.set_xlim(0, i0 * 1.08)
    ax.legend(fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
    ax.spines[["top", "right"]].set_visible(False)
    print(f"{name}: I0 {i0:.4f} V; first-level k {k1:.3f}/fraction; stray-light fit k {k:.2f}, "
          f"s {s:.3f}, RMS {rms * 1000:.1f} mV; within-fill SD {sd[1:].min() * 1000:.2f}-{sd[1:].max() * 1000:.2f} mV")
fig.suptitle("Dye concentration against raw photodiode voltage: static dilution series, 30 Nov",
             x=0.01, ha="left", fontsize=13, fontweight="bold")
fig.tight_layout()
fig.savefig(HERE / "optical_raw_volts.png", dpi=160)
print("wrote results/optical_raw_volts.png")
