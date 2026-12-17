"""Bubble features in the optical cells, from the 1 Dec injection trials (cells in no-gain mode left out).
An event is a run of samples that differ from the cell's 2 s running median by more than 5%, in one
direction. (a) One trial's OA cell in absorbance: microbubbles are one- or two-sample dips (the cell
briefly reads brighter); a large bubble is a flat-topped excursion lasting a fraction of a second.
The report's filter chain removes both. (b) Every event's duration against its size.
Writes results/fig_bubbles.png.
    python results/fig_bubbles.py"""
import csv
import glob
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
import injection_analysis as ia  # noqa: E402
import matlab_style as ms  # noqa: E402

ms.use()
EXAMPLE = ROOT / "injection_data" / "A1_inject_0.5mLdye_aim-ICA_20261201-221317.csv"
EVENT_FRAC = 0.05      # an event: more than 5% away from the 2 s running median
LARGE_S = 0.1          # events lasting at least this long are large bubbles
NO_GAIN_V = 0.1


def odd(s, fs):
    return 2 * round(s * fs / 2) + 1


def chain(v, fs):
    v = ia.median_filter(list(v), odd(ia.MEDIAN_S, fs))
    v = ia.median_filter(v, odd(ia.BUBBLE_S, fs))
    return np.array(ia.moving_average(v, max(1, round(ia.SMOOTH_S * fs))))


def events(v, fs):
    med = np.array(ia.median_filter(list(v), odd(2.0, fs)))
    q = v / med - 1
    out, i = [], 0
    while i < len(q):
        if abs(q[i]) <= EVENT_FRAC:
            i += 1
            continue
        j = i
        while j < len(q) and abs(q[j]) > EVENT_FRAC and np.sign(q[j]) == np.sign(q[i]):
            j += 1
        seg = q[i:j]
        out.append(((j - i) / fs, seg[np.argmax(np.abs(seg))]))
        i = j
    return out


ev = []
for f in sorted(glob.glob(str(ROOT / "injection_data" / "*aim-*_20261201-*.csv"))):
    if "processed" in f:
        continue
    rows = list(csv.DictReader(open(f, newline="")))
    t = np.array([float(r["time_s"]) for r in rows])
    fs = (len(t) - 1) / t[-1]
    for col in ("ads_A1_V", "ads_A0_V"):
        v = np.array([float(r[col]) for r in rows])
        if np.median(v[t < 5]) >= NO_GAIN_V:
            ev += events(v, fs)
ev = np.array(ev)
dur, amp = ev[:, 0], ev[:, 1]
large = dur >= LARGE_S
print(f"{len(ev)} events: microbubbles {np.sum(~large)} (median size {np.median(np.abs(amp[~large])):.0%}, "
      f"{np.mean(amp[~large] > 0):.0%} brighter), large bubbles {np.sum(large)} (median size "
      f"{np.median(np.abs(amp[large])):.0%}, 90th percentile {np.percentile(np.abs(amp[large]), 90):.0%}, "
      f"{np.mean(amp[large] > 0):.0%} brighter); longest {dur.max():.2f} s")

fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.3, 1]})
rows = list(csv.DictReader(open(EXAMPLE, newline="")))
t = np.array([float(r["time_s"]) for r in rows])
fs = (len(t) - 1) / t[-1]
v = np.array([float(r["ads_A1_V"]) for r in rows])
i0 = np.median(v[t < 5])
m = t <= 20
axs[0].plot(t[m], np.log10(i0 / v[m]), color=ms.BLUE, lw=0.7, label="Raw")
axs[0].plot(t[m], np.log10(i0 / chain(v, fs)[m]), color=ms.ORANGE, lw=1.5, label="Filtered")
axs[0].annotate("Large bubble", xy=(12.1, -0.70), xytext=(14.2, -0.55), arrowprops=dict(arrowstyle="->"))
axs[0].annotate("Microbubbles", xy=(1.3, -0.12), xytext=(3.2, -0.35), arrowprops=dict(arrowstyle="->"))
axs[0].set_xlabel("Time (s)")
axs[0].set_ylabel("Absorbance")
axs[0].set_title("(a) OA cell, 1 Dec 22:13")
axs[0].legend(loc="lower right")
axs[0].set_xlim(0, 20)

ax = axs[1]
for sel, c, lab in ((amp > 0, ms.BLUE, "Brighter (absorbance dip)"), (amp < 0, ms.ORANGE, "Darker (absorbance rise)")):
    ax.scatter(dur[sel] * np.exp(np.random.default_rng(0).uniform(-0.08, 0.08, sel.sum())),
               np.abs(amp[sel]) * 100, s=8, color=c, alpha=0.5, label=lab)
ax.axvline(LARGE_S, color="k", ls="--", lw=1)
ax.text(0.03, 0.97, "Microbubbles", transform=ax.transAxes, va="top")
ax.text(0.97, 0.97, "Large bubbles", transform=ax.transAxes, va="top", ha="right")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("Event duration (s)")
ax.set_ylabel("Change from running median (%)")
ax.set_title("(b) Every event, 1 Dec trials")
ax.legend(loc="lower right", fontsize=8)
fig.tight_layout()
fig.savefig(HERE / "fig_bubbles.png")
print("wrote results/fig_bubbles.png")

# Panel (a) on its own, for the report.
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.plot(t[m], np.log10(i0 / v[m]), color=ms.BLUE, lw=0.7, label="Raw")
ax.plot(t[m], np.log10(i0 / chain(v, fs)[m]), color=ms.ORANGE, lw=1.5, label="Filtered")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Absorbance")
ax.set_title("OA cell, 1 Dec 22:13")
ax.legend(loc="lower right")
ax.set_xlim(0, 20)
fig.tight_layout()
fig.savefig(HERE / "fig_bubbles_trace.png")
print("wrote results/fig_bubbles_trace.png")
