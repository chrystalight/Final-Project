"""Ambient-light sensitivity test (16 Dec, 13:35): pump off, fluid in the loop, no dye. The light at
the housings was changed in steps (3.7 lux from 0 s, 305 lux from 30 s, 17 lux from 60 s, about 8 lux from
80 s; measured with a phone light meter at the housing). Only 0-95 s is part of the test.
Absorbance of each cell after the report's filter chain, relative to the 3.7 lux stretch;
plotted as the mean (+/- 1 SD) over each light level against lux, first 2 s after each change skipped.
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
STEPS = [(0, 3.7), (30, 305), (60, 17), (80, 8)]   # last level: notes said 21 lux, corrected to about 8
END = 95                       # the rest of the recording is not part of the test

rows = list(csv.DictReader(open(F, newline="")))
t = np.array([float(r["time_s"]) for r in rows])
fs = (len(t) - 1) / t[-1]


def odd(s):
    return 2 * round(s * fs / 2) + 1


def chain(v):
    v = ia.median_filter(list(v), odd(ia.MEDIAN_S))
    v = ia.median_filter(v, odd(ia.BUBBLE_S))
    return np.array(ia.moving_average(v, max(1, round(ia.SMOOTH_S * fs))))


SETTLE = 2.0                   # s skipped after each light change
fig, ax = plt.subplots(figsize=(5.8, 3.8))
for col, name, c, mk, dx in (("ads_A1_V", "OA cell", ms.BLUE, "o", 0.97),
                             ("ads_A0_V", "ICA cell", ms.ORANGE, "s", 1.03)):
    v = chain([float(r[col]) for r in rows])
    ref = np.median(v[(t >= 2) & (t < 28)])
    A = np.log10(ref / v)
    lux, mean, sd = [], [], []
    for (s0, lx), (s1, _) in zip(STEPS, STEPS[1:] + [(END, None)]):
        k = (t >= max(s0, 1) + SETTLE) & (t < s1)
        lux.append(lx); mean.append(A[k].mean()); sd.append(A[k].std())
    lux, mean, sd = np.array(lux), np.array(mean), np.array(sd)
    ax.errorbar(lux * dx, mean, yerr=sd, fmt=mk, color=c, mfc="white", mew=1.4, ms=7, capsize=3,
                label=name)
    print(name, " ".join(f"{l:g} lux: {m:+.4f} (SD {d:.4f})" for l, m, d in zip(lux, mean, sd)))
ax.axhline(0, color="0.5", lw=0.8)
ax.set_xscale("log")
ax.set_xlabel("Light at the housing (lux)")
ax.set_ylabel("Absorbance change")
ax.set_ylim(-0.03, 0.03)
ax.legend(loc="upper left")
fig.tight_layout()
fig.savefig(HERE / "fig_ambient_light.png")
print("wrote results/fig_ambient_light.png")
