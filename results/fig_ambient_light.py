"""Ambient-light sensitivity test (16 Dec, 13:35): pump off, fluid in the loop, no dye. The light at
the housings was changed in steps (3.7 lux from 0 s, 305 lux from 30 s, 17 lux from 60 s, 21 lux from
80 s; measured with a phone light meter at the housing). Only 0-95 s is part of the test.
Absorbance of each cell after the report's filter chain, relative to the 3.7 lux stretch.
Writes results/fig_ambient_light.png.
    python results/fig_ambient_light.py"""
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
F = HERE.parent / "injection_data" / "A1_inject_4mLdye_aim-Both_20261216-133538.csv"
STEPS = [(0, 3.7), (30, 305), (60, 17), (80, 21)]
END = 95                       # the rest of the recording is not part of the test
OA_THR, REFLUX = 0.038, 0.0157

rows = list(csv.DictReader(open(F, newline="")))
t = np.array([float(r["time_s"]) for r in rows])
fs = (len(t) - 1) / t[-1]


def odd(s):
    return 2 * round(s * fs / 2) + 1


def chain(v):
    v = ia.median_filter(list(v), odd(ia.MEDIAN_S))
    v = ia.median_filter(v, odd(ia.BUBBLE_S))
    return np.array(ia.moving_average(v, max(1, round(ia.SMOOTH_S * fs))))


fig, axs = plt.subplots(2, 1, figsize=(8, 5.6), sharex=True)
m = (t >= 1) & (t <= END)
for ax, (col, name, thr, lab) in zip(axs, (("ads_A1_V", "OA cell", OA_THR, "OA threshold"),
                                           ("ads_A0_V", "ICA cell", REFLUX, "Reflux limit"))):
    v = chain([float(r[col]) for r in rows])
    ref = np.median(v[(t >= 2) & (t < 28)])
    A = np.log10(ref / v)
    ax.plot(t[m], A[m], color=ms.BLUE, lw=1)
    for s, _ in STEPS[1:]:
        ax.axvline(s, color="k", ls=":", lw=0.8)
    ax.axhline(thr, color=ms.ORANGE, ls="--", lw=1.2, label=f"{lab} (±{thr})")
    ax.axhline(-thr, color=ms.ORANGE, ls="--", lw=1.2)
    ax.set_ylabel("Absorbance change")
    ax.set_title(name)
    ax.set_ylim(-0.06, 0.06)
    ax.legend(loc="lower left")
for (s, lux), (s2, _) in zip(STEPS, STEPS[1:] + [(END, None)]):
    axs[0].text((s + s2) / 2, 0.052, f"{lux:g} lux", ha="center", va="top", fontsize=9)
axs[1].set_xlabel("Time (s)")
axs[1].set_xlim(0, END)
fig.tight_layout()
fig.savefig(HERE / "fig_ambient_light.png")
print("wrote results/fig_ambient_light.png")
