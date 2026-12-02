"""Cutoff frequencies of the filters in injection_analysis, at the logging rate (37 Hz).
Running means: exact boxcar response. Running medians are nonlinear, but they scale with the input
(median(a x) = a median(x)), so a sine's gain depends on frequency alone: measured by a sine sweep.
Run from the project folder:  python results/filter_cutoffs.py"""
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

FS = 37.0  # Hz, RATE_ALL_HZ in injection_gui.py (measured 37.0 in the steady-state trial)


def mean_n(seconds):  # samples actually averaged by ia.moving_average (centred: 2*(k//2)+1)
    k = max(1, round(seconds * FS))
    return 2 * (k // 2) + 1


def median_n(seconds):
    return 2 * round(seconds * FS / 2) + 1


def boxcar_gain(f, n):
    x = np.pi * np.asarray(f) / FS
    with np.errstate(invalid="ignore", divide="ignore"):
        g = np.abs(np.sin(n * x) / (n * np.sin(x)))
    return np.where(x == 0, 1.0, g)


def sweep_gain(f, filt, seconds=60):
    """Gain of filt for a unit sine at f: amplitude of the fitted fundamental in the middle half."""
    t = np.arange(int(seconds * FS)) / FS
    x = np.sin(2 * np.pi * f * t + 0.3)
    y = np.array(filt(list(x)))
    m = slice(len(t) // 4, 3 * len(t) // 4)
    basis = np.column_stack([np.sin(2 * np.pi * f * t[m]), np.cos(2 * np.pi * f * t[m])])
    c, *_ = np.linalg.lstsq(basis, y[m], rcond=None)
    return math.hypot(*c)


def cutoff(freqs, gains, level=1 / math.sqrt(2)):
    """First frequency where the gain falls below level (linear interpolation)."""
    for i in range(1, len(freqs)):
        if gains[i] < level <= gains[i - 1]:
            return freqs[i - 1] + (level - gains[i - 1]) * (freqs[i] - freqs[i - 1]) / (gains[i] - gains[i - 1])
    return float("nan")


def med(seconds):
    return lambda v: ia.median_filter(v, median_n(seconds))


def mean(seconds):
    return lambda v: ia.moving_average(v, max(1, round(seconds * FS)))


def chain(*fs):
    def run(v):
        for f in fs:
            v = f(v)
        return v
    return run


freqs = np.concatenate([np.linspace(0.01, 1, 100), np.linspace(1.02, FS / 2 - 0.05, 120)])
filters = [  # name, samples, kind, function
    ("0.1 s median (spikes)", median_n(ia.MEDIAN_S), "median", med(ia.MEDIAN_S)),
    ("2 s median (bubbles)", median_n(ia.BUBBLE_S), "median", med(ia.BUBBLE_S)),
    ("0.5 s mean (smoothing)", mean_n(ia.SMOOTH_S), "mean", mean(ia.SMOOTH_S)),
    ("1.5 s mean (detection)", mean_n(ia.DETECT_S), "mean", mean(ia.DETECT_S)),
    ("1 s mean (pressure / flow)", mean_n(ia.FLOW_SMOOTH_S), "mean", mean(ia.FLOW_SMOOTH_S)),
    ("optical chain: 0.1 s med + 2 s med + 0.5 s mean", None, "chain",
     chain(med(ia.MEDIAN_S), med(ia.BUBBLE_S), mean(ia.SMOOTH_S))),
    ("detection chain: optical chain + 1.5 s mean", None, "chain",
     chain(med(ia.MEDIAN_S), med(ia.BUBBLE_S), mean(ia.SMOOTH_S), mean(ia.DETECT_S))),
]
results = []
print(f"sampling {FS} Hz, Nyquist {FS / 2} Hz")
for name, n, kind, fn in filters:
    if kind == "mean":
        g = boxcar_gain(freqs, n)
    else:
        g = np.array([sweep_gain(f, fn) for f in freqs])
    fc = cutoff(freqs, g)
    band = lambda lo, hi: 20 * math.log10(max(g[(freqs >= lo) & (freqs <= hi)].max(), 1e-6))
    at = {0.1: float(np.interp(0.1, freqs, g)), "pump": band(5, 8), "15": band(14, 16)}
    results.append((name, n, kind, fc, g, at))
    span = f"{n} samples = {n / FS:.3f} s" if n else ""
    extra = f", first null {FS / n:.2f} Hz" if kind == "mean" else ""
    print(f"{name:48} {span:22} -3 dB at {fc:.3f} Hz{extra}; gain at 0.1 Hz {at[0.1]:.3f}, "
          f"worst case 5-8 Hz {at['pump']:.0f} dB, 14-16 Hz {at['15']:.0f} dB")

fig, ax = plt.subplots(figsize=(13, 5.2))
style = {"median": "--", "mean": "-", "chain": "-"}
for name, n, kind, fc, g, _ in results:
    lw = 2.4 if kind == "chain" else 1.2
    ax.semilogx(freqs, 20 * np.log10(np.maximum(g, 1e-4)), ls=style[kind], lw=lw,
                label=f"{name}: {fc:.2f} Hz")
ax.axhline(-3, color="0.6", lw=0.8, ls=":")
ax.text(freqs[0], -2.6, "-3 dB", fontsize=8, color="0.4")
ax.axvspan(5, 8, color="#c0662b", alpha=0.12)
ax.text(6.3, -55, "pump\npulsation", fontsize=8, ha="center", color="#c0662b")
ax.axvspan(0.01, 0.3, color="#1f8a9a", alpha=0.08)
ax.text(0.05, -55, "dye pulses\n(seconds long)", fontsize=8, ha="center", color="#1f8a9a")
ax.set_ylim(-60, 3)
ax.set_xlim(freqs[0], FS / 2)
ax.set_xlabel("frequency (Hz)")
ax.set_ylabel("gain (dB)")
ax.set_title(f"Filter frequency responses at {FS:.0f} Hz sampling (medians measured by sine sweep)",
             loc="left", fontsize=11)
ax.legend(fontsize=8.5, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), title="-3 dB cutoff")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "filter_cutoffs.png", dpi=150)
print("wrote filter_cutoffs.png")
