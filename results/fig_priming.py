"""Prime detection from the pump ripple (priming run 1, 2 Dec 11:49). The pump was started at
about 8 s with air still in the OA line; the femoral outlet was clamped at 100 s, which pushed
liquid up into the OA line. (a, b) 4 s of the raw OA pressure signal (mean removed, same scale)
before and after the OA line filled. (c) Ripple (sd of the raw signal over 5 s, the health
monitor's measure) on both branches, with the 40 mV 'primed' threshold.
Writes results/fig_priming.png.
    python results/fig_priming.py"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import matlab_style as ms

ms.use()
HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE.parent / "injection_data" / "A1_inject_1mLdye_aim-Both_20261202-115432.csv",
                                newline="")))
t = np.array([float(r["time_s"]) for r in rows])
oa = np.array([float(r["ads_A2_V"]) for r in rows])
ica = np.array([float(r["ads_A3_V"]) for r in rows])
PRIMED_MV, WIN, T_END = 40, 5.0, 120
SNIPS = (("OA line not primed", 40.0), ("OA line primed", 110.0))

fig = plt.figure(figsize=(9, 6))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15], hspace=0.4, wspace=0.08)
for j, (lab, t0) in enumerate(SNIPS):
    ax = fig.add_subplot(gs[0, j])
    m = (t >= t0) & (t < t0 + 4)
    y = (oa[m] - oa[m].mean()) * 1000
    ax.plot(t[m] - t0, y, color=ms.BLUE, lw=1)
    ax.set_ylim(-450, 450)
    ax.set_xlim(0, 4)
    ax.set_title(f"({'ab'[j]}) {lab}: ripple {y.std():.0f} mV")
    ax.set_xlabel("Time (s)")
    if j == 0:
        ax.set_ylabel("OA pressure signal (mV)")
    else:
        ax.set_yticklabels([])

ax = fig.add_subplot(gs[1, :])
centres = np.arange(WIN / 2, T_END + WIN / 2, 1.0)
for y, c, lab in ((oa, ms.BLUE, "OA branch"), (ica, ms.ORANGE, "ICA branch")):
    rip = [y[(t >= c0 - WIN / 2) & (t < c0 + WIN / 2)].std() * 1000 for c0 in centres]
    ax.plot(centres, rip, color=c, label=lab)
ax.axhline(PRIMED_MV, color="k", ls="--", lw=1, label=f"Primed threshold ({PRIMED_MV} mV)")
# Priming times from a video of the run, which started 9 s after the recording (aligned on
# the pump start): seen primed at 17 s (ICA) and 106 s (OA) of video = 8 s and 97 s here.
VIDEO_OFFSET = 9
for x, y, lab, ha in ((17 - VIDEO_OFFSET, 205, "ICA branch seen primed", "left"),
                      (106 - VIDEO_OFFSET, 205, "OA branch\nseen primed", "right"),
                      (100, 280, "Femoral outlet\nclamped", "left")):
    ax.axvline(x, color="0.5", ls=":", lw=1)
    ax.text(x + (0.8 if ha == "left" else -0.8), y, lab, fontsize=9, va="top", ha=ha)
ax.set_xlim(0, T_END)
ax.set_ylim(0, 300)
ax.set_xlabel("Time (s)")
ax.set_ylabel("Ripple, SD over 5 s (mV)")
ax.set_title("(c) Pump ripple on each branch")
ax.legend(loc="upper center", ncol=3, fontsize=8.5)
fig.savefig(HERE / "fig_priming.png")
print("wrote results/fig_priming.png")
