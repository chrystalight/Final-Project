"""Is the 15 Hz line in the 37 Hz recordings real, or an alias? Spectra of fast single-input
recordings (fast_sampling.py), next to the same data thinned to 37 Hz.
    python results/fast_sampling_psd.py                  (newest fast_A*.csv set)
    python results/fast_sampling_psd.py file1.csv ...
Writes results/fast_sampling_psd.png."""
import csv
import glob
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import injection_analysis as ia  # noqa: E402

SLOW = 37.0  # the all-inputs logging rate
NAMES = {0: "ICA cell (A0)", 1: "OA cell (A1)", 2: "OA pressure (A2)", 3: "ICA pressure (A3)"}


def load(path):
    with open(path, newline="") as f:
        rows = list(csv.reader(f))[1:]
    t = np.array([float(r[0]) for r in rows])
    v = np.array([float(r[1]) for r in rows])
    ch = int(re.search(r"fast_A(\d)", Path(path).name)[1])
    if ch >= 2:  # pressure -> flow deviation, mL/min
        fc = ia.load_flow_calibration(ia.default_flow_calibration_paths())
        y, unit = fc.slope * (v - v.mean()), "mL/min"
    else:  # optical -> absorbance
        y, unit = np.log10(v[: max(10, len(v) // 10)].mean() / np.maximum(v, 1e-6)), "absorbance"
    return ch, t, y, unit


def uniform(t, y, rate):
    """Resample onto an even grid (the firmware's timing jitters slightly)."""
    tg = np.arange(t[0], t[-1], 1 / rate)
    return tg, np.interp(tg, t, y)


def psd(y, rate, seg_s=4.0):
    n = min(len(y), int(seg_s * rate))
    w = np.hanning(n)
    segs = [y[i:i + n] - y[i:i + n].mean() for i in range(0, len(y) - n + 1, n // 2)]
    p = np.mean([np.abs(np.fft.rfft(s * w)) ** 2 for s in segs], axis=0) / (rate * np.sum(w ** 2))
    return np.fft.rfftfreq(n, 1 / rate), 2 * p


def peaks(f, p, fmin=1.0, k=6):
    """The k strongest local maxima above fmin, at least 1 Hz apart."""
    idx = [i for i in range(1, len(p) - 1) if f[i] > fmin and p[i] >= p[i - 1] and p[i] >= p[i + 1]]
    out = []
    for i in sorted(idx, key=lambda i: -p[i]):
        if all(abs(f[i] - f[j]) >= 1.0 for j in out):
            out.append(i)
        if len(out) == k:
            break
    return sorted(out, key=lambda i: f[i])


def fold(f, rate=SLOW):
    """Where a component at f lands after sampling at rate."""
    r = f % rate
    return min(r, rate - r)


files = sys.argv[1:]
if not files:
    all_fast = sorted(glob.glob(str(HERE.parent / "steady state trial" / "fast_A*_*.csv")))
    if not all_fast:
        sys.exit("No fast_A*.csv files yet: run python fast_sampling.py first.")
    stamp = re.search(r"_(\d{8}-\d{6})\.csv$", all_fast[-1])[1]
    files = [f for f in all_fast if stamp in f]

fig, axs = plt.subplots(len(files), 1, figsize=(11, 3.4 * len(files)), squeeze=False)
for ax, path in zip(axs[:, 0], files):
    ch, t, y, unit = load(path)
    fast = (len(t) - 1) / (t[-1] - t[0])
    tf, yf = uniform(t, y, fast)
    f1, p1 = psd(yf, fast)
    ts, ys = uniform(t, y, SLOW)  # the same signal as the 37 Hz logger would see it (no anti-alias filter)
    f2, p2 = psd(ys, SLOW)
    print(f"\n{NAMES[ch]}: {len(t)} samples, {fast:.1f} Hz (Nyquist {fast / 2:.1f} Hz)")
    print("  strongest lines in the fast recording, and where each lands at 37 Hz:")
    for i in peaks(f1, p1):
        tag = "" if f1[i] <= SLOW / 2 else f"  <- above 18.5 Hz, aliases to {fold(f1[i]):.1f} Hz"
        print(f"    {f1[i]:6.2f} Hz  {10 * np.log10(p1[i]):6.1f} dB{tag}")
    band = (f1 > 14) & (f1 < 16.5)
    near15 = f1[band][np.argmax(p1[band])]
    src = [f1[i] for i in peaks(f1, p1, k=10) if f1[i] > SLOW / 2 and abs(fold(f1[i]) - near15) < 0.8]
    floor = np.median(p1[(f1 > 1)])
    real15 = p1[band].max() > 10 * floor
    print(f"  15 Hz band in the fast data: {'a real line' if real15 else 'nothing above the floor'} "
          f"({near15:.2f} Hz, {10 * np.log10(p1[band].max() / floor):+.0f} dB over the median floor)")
    if src:
        print(f"  components above 18.5 Hz that fold onto it at 37 Hz: {', '.join(f'{s:.1f} Hz' for s in src)}")
    verdict = ("real (present when sampled fast)" if real15 and not src else
               "alias of " + ", ".join(f"{s:.1f} Hz" for s in src) if src and not real15 else
               "both: a real line plus folded energy" if src else "no 15 Hz line in this run")
    print(f"  verdict: {verdict}")

    ax.semilogy(f1, p1, color="#0b1f4b", lw=1.2, label=f"recorded at {fast:.0f} Hz")
    ax.semilogy(f2, p2, color="#d10f58", lw=1.2, ls="--", label="same signal thinned to 37 Hz")
    ax.axvline(SLOW / 2, color="0.6", lw=0.8, ls=":")
    ax.text(SLOW / 2, ax.get_ylim()[1], " 37 Hz Nyquist", fontsize=8, va="top", color="0.4")
    ax.axvspan(14, 16.5, color="#c0662b", alpha=0.12)
    for s in src:
        ax.annotate(f"{s:.1f} Hz folds to {fold(s):.1f}", xy=(s, np.interp(s, f1, p1)), fontsize=8,
                    xytext=(5, 10), textcoords="offset points", color="#c0662b")
    ax.set_title(f"{NAMES[ch]}: {verdict}", loc="left", fontsize=10)
    ax.set_ylabel(f"PSD ({unit})²/Hz")
    ax.set_xlim(0, fast / 2)
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)
axs[-1, 0].set_xlabel("frequency (Hz)")
fig.tight_layout()
fig.savefig(HERE / "fast_sampling_psd.png", dpi=150)
print("\nwrote results/fast_sampling_psd.png")
