"""Bubble detection tested on the 16 Dec session: fraction of samples marked as macrobubbles in each
cell (OA and ICA), for the ten test injections, the three trials with air in the OA cell (15:35,
15:48, 16:10) and the deliberate bubble injection (16:15), against the 5% flag limit. Same rule as
injection_analysis.analyze (0.1 s median, then remove_bubbles with both=True).
Writes results/fig_bubble_validation.png.
    python results/fig_bubble_validation.py"""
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
FLAG = 0.05
GROUPS = [("Test injections: good", ["155608", "155722", "134013", "134253"]),
          ("Test injections: bad", ["134451", "160406", "160628", "160911", "161252", "161412"]),
          ("Air in OA cell", ["153558", "154834", "161035"]),
          ("Bubble\ninjection", ["161550"])]


def frac(stamp, col):
    name = next(p for p in DATA.glob(f"A1_inject_*_20261216-{stamp}.csv"))
    inp = ia.read_trace_inputs(str(name))
    t = np.array(ia.read_trace(str(name))[0])
    rate = (len(t) - 1) / (t[-1] - t[0])
    filt = ia.median_filter(list(inp[col]), 2 * round(ia.MEDIAN_S * rate / 2) + 1)
    return ia.remove_bubbles(filt, rate, both=True)[1]


fig, ax = plt.subplots(figsize=(10, 3.8))
x, ticks, labels, centres = 0, [], [], []
for g, (gname, stamps) in enumerate(GROUPS):
    start = x
    for k, s in enumerate(stamps):
        oa, ica = 100 * frac(s, "ads_A1_V"), 100 * frac(s, "ads_A0_V")
        ax.bar(x - 0.2, oa, 0.4, color=ms.BLUE, label="OA cell" if x == 0 else None)
        ax.bar(x + 0.2, ica, 0.4, color=ms.ORANGE, label="ICA cell" if x == 0 else None)
        print(f"{gname.replace(chr(10), ' ')} {s}: OA {oa:.1f}%  ICA {ica:.1f}%")
        ticks.append(x)
        labels.append(str(k + 1))
        x += 1
    centres.append(((start + x - 1) / 2, gname))
    if g < len(GROUPS) - 1:
        ax.axvline(x - 0.5 + 0.5, color="0.8", lw=0.8)
        x += 1
ax.axhline(100 * FLAG, color="k", ls="--", lw=1, label="Flag limit (5%)")
ax.set_xticks(ticks, labels, fontsize=9)
for c, gname in centres:
    ax.text(c, -0.16, gname, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=10)
ax.set_ylabel("Samples marked as\nmacrobubbles (%)")
ax.set_ylim(0, 55)
ax.set_xlim(-0.8, x - 0.2)
ax.legend(loc="upper left", fontsize=9)
fig.tight_layout()
fig.subplots_adjust(bottom=0.25)
fig.savefig(HERE / "fig_bubble_validation.png")
print("wrote results/fig_bubble_validation.png")
