"""Figure: plain 2 s running median vs bubble removal, on real traces.
Run from the project folder:  python results/median_vs_bubble.py"""
import glob
import math
import statistics
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import injection_analysis as ia  # noqa: E402


def chains(f, col):
    inp = ia.read_trace_inputs(f)
    t, _, _ = ia.read_trace(f)
    v = inp[col]
    rate = (len(t) - 1) / (t[-1] - t[0])
    base = [i for i in range(len(t)) if t[i] < 5]
    step1 = ia.median_filter(v, 2 * round(ia.MEDIAN_S * rate / 2) + 1)
    bub, frac = ia.remove_bubbles(step1, rate)  # the one-sided alternative we compared
    smooth = round(ia.SMOOTH_S * rate)
    out = {"raw": v,
           "plain 2 s median": ia.moving_average(ia.median_filter(step1, 2 * round(2.0 * rate / 2) + 1), smooth),
           "one-sided bubble removal": ia.moving_average(bub, smooth)}
    i0 = statistics.fmean(out["one-sided bubble removal"][i] for i in base)
    return t, {k: [math.log10(i0 / max(x, 1e-6)) for x in vals] for k, vals in out.items()}, frac, base[-1] + 1


STYLE = {"raw": ("#cfcfcf", 0.8), "plain 2 s median": ("#1f8a9a", 2.2), "one-sided bubble removal": ("#d4a017", 1.6)}
fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), dpi=150)
cases = [(str(next(iter(glob.glob(str(HERE.parent / "injection_data" / "*211338.csv"))))), "ads_A1_V",
          "Bubbly OA trace (21:13): the same"),
         (str(next(iter(glob.glob(str(HERE.parent / "injection_data" / "*220046.csv"))))), "ads_A0_V",
          "Saturated ICA cell (22:00): median better")]
for ax, (f, col, title) in zip(axs, cases):
    t, A, frac, b = chains(f, col)
    for k, vals in A.items():
        c, lw = STYLE[k]
        ax.plot(t, vals, color=c, lw=lw, label=k if k != "one-sided bubble removal" else f"one-sided bubble removal ({frac:.0%} replaced)")
    pb, pm = max(A["one-sided bubble removal"][b:]), max(A["plain 2 s median"][b:])
    pk = max(range(b, len(t)), key=lambda i: A["plain 2 s median"][i])
    cell = "OA" if col == "ads_A1_V" else "ICA"
    stamp = Path(f).stem[-6:-2]
    if "Saturated" in title:
        ax.set_xlim(t[pk] - 6, t[pk] + 8)
    ax.set_ylim(-0.1 * pb, pb * 1.25)
    ax.axhline(0, color="k", lw=0.5)
    ax.set_title(f"{title}" + chr(10) + f"peak A: median {pm:.3f}, one-sided filter {pb:.3f}", fontsize=10.5)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel(f"Absorbance, {cell} cell")
    ax.legend(fontsize=8, loc="upper right")
fig.suptitle("Plain 2 s median vs one-sided bubble removal: both remove bubbles; classification is identical." + chr(10)
             + "Where they differ (right), the one-sided filter kept dark noise spikes from a nearly black cell.", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.90))
fig.savefig(HERE / "median_vs_bubble.png")
print("saved")
