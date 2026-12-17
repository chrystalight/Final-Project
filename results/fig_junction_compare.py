"""Junction ("Both") injections before and after the cells were brought back to full brightness:
1 Dec 21:10 (0.5 mL, passed as GOOD: ICA reflux 0.009, under the 0.0157 limit) against
16 Dec 13:44 (failed for ICA reflux of 0.058). Top: raw cell voltage; bottom: absorbance after
the report's filter chain, relative to each trial's 5 s baseline.
Writes results/fig_junction_compare.png.
    python results/fig_junction_compare.py"""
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
import matlab_style as ms  # noqa: E402

ms.use()
DATA = HERE.parent / "injection_data"
TRIALS = [("1 Dec, 21:10", DATA / "A1_inject_0.5mLdye_aim-Both_20261201-211042.csv", ms.BLUE),
          ("16 Dec, 13:44", DATA / "A1_inject_4mLdye_aim-Both_20261216-134451.csv", ms.ORANGE)]
OA_THR, REFLUX = 0.038, 0.0157
T_MAX = 30


def chain(v, fs):
    odd = lambda s: 2 * round(s * fs / 2) + 1  # noqa: E731
    v = ia.median_filter(list(v), odd(ia.MEDIAN_S))
    v = ia.median_filter(v, odd(ia.BUBBLE_S))
    return np.array(ia.moving_average(v, max(1, round(ia.SMOOTH_S * fs))))


fig, axs = plt.subplots(2, 2, figsize=(10, 6.4), sharex=True)
for label, path, color in TRIALS:
    rows = list(csv.DictReader(open(path, newline="")))
    t = np.array([float(r["time_s"]) for r in rows])
    fs = (len(t) - 1) / t[-1]
    m = t <= T_MAX
    for j, (col, name) in enumerate((("ads_A1_V", "OA cell"), ("ads_A0_V", "ICA cell"))):
        raw = np.array([float(r[col]) for r in rows])
        v = chain(raw, fs)
        i0 = np.median(v[t < 5])
        axs[0, j].plot(t[m], raw[m], color=color, lw=0.6, label=f"{label} (baseline {i0:.2f} V)")
        axs[1, j].plot(t[m], np.log10(i0 / v[m]), color=color, lw=1.3, label=label)
        axs[0, j].set_title(name)
for j, (thr, lab) in enumerate(((OA_THR, "OA threshold"), (REFLUX, "Reflux limit"))):
    axs[1, j].axhline(thr, color="k", ls="--", lw=1, label=f"{lab} ({thr})")
    axs[0, j].set_ylabel("Raw voltage (V)")
    axs[1, j].set_ylabel("Absorbance")
    axs[1, j].set_xlabel("Time (s)")
    axs[0, j].set_ylim(0, 4.2)
    axs[0, j].legend(loc="center right", fontsize=8)
    axs[1, j].legend(loc="upper right", fontsize=8)
axs[1, 0].set_xlim(0, T_MAX)
fig.tight_layout()
fig.savefig(HERE / "fig_junction_compare.png")
print("wrote results/fig_junction_compare.png")
