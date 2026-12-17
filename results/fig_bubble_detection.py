"""Bubble detection on the 16 Dec trials. (a) OA cell with bubbles (15:48) and (b) after the air
was cleared (15:56), raw voltage with the samples bubble detection marks shaded. (The fraction marked
on every trial is in fig_bubble_validation.py.) Same steps as
injection_analysis.analyze: 0.1 s running median, then remove_bubbles (2 s running median;
a sample is a bubble if it is brighter or darker than that by more than 10% and 5 robust sigma,
padded 0.2 s). Microbubbles (spikes the 0.1 s median removes, 1-2 samples) are found with the same
rule on the raw signal and drawn as dots; they are not counted.
Writes results/fig_bubble_detection.png.
    python results/fig_bubble_detection.py"""
import statistics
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
TRIALS = [("13:40", "Good (late)", "A1_inject_4mLdye_aim-Both_20261216-134013.csv"),
          ("13:42", "Good", "A1_inject_4mLdye_aim-Both_20261216-134253.csv"),
          ("13:44", "Junction", "A1_inject_4mLdye_aim-Both_20261216-134451.csv"),
          ("15:35", "Good, bubbles", "A1_inject_unknownmLdye_aim-expert_baseline_20261216-153558.csv"),
          ("15:48", "Good, bubbles", "A1_inject_unknownmLdye_aim-no_bubble_20261216-154834.csv"),
          ("15:56", "Good", "A1_inject_unknownmLdye_aim-really_no_bubble_good_injection_20261216-155608.csv"),
          ("15:57", "Good (slow)", "A1_inject_unknownmLdye_aim-good_injection_slow_20261216-155722.csv")]


def bubble_mask(volts, rate, window_s=ia.BUBBLE_S, frac=ia.BUBBLE_FRAC, k=5.0, pad_s=0.2):
    """The mask remove_bubbles(both=True) builds (same rule), so the marked samples can be drawn."""
    n = len(volts)
    trend = ia.median_filter(volts, 2 * round(window_s * rate / 2) + 1)
    resid = [v - tr for v, tr in zip(volts, trend)]
    s = max(ia.robust_sigma(resid), 1e-6)
    level = statistics.median(volts)
    bad = [abs(r) > max(k * s, frac * max(tr, level)) for r, tr in zip(resid, trend)]
    pad = round(pad_s * rate)
    if pad_s == 0:
        return np.array(bad)
    mask = np.zeros(n, bool)
    for i in np.flatnonzero(bad):
        mask[max(0, i - pad):i + pad + 1] = True
    return mask


def load(name):
    inp = ia.read_trace_inputs(str(DATA / name))
    t = np.array(ia.read_trace(str(DATA / name))[0])
    rate = (len(t) - 1) / (t[-1] - t[0])
    v = np.array(inp["ads_A1_V"])
    filt = ia.median_filter(list(v), 2 * round(ia.MEDIAN_S * rate / 2) + 1)
    _, frac = ia.remove_bubbles(filt, rate, both=True)
    mask = bubble_mask(filt, rate)
    assert abs(mask.mean() - frac) < 1e-9
    # microbubbles: spikes in the raw signal (same rule, unpadded) that the 0.1 s median removes
    raw_hit, filt_hit = bubble_mask(list(v), rate, pad_s=0), bubble_mask(filt, rate, pad_s=0)
    e = np.diff(np.r_[0, raw_hit.astype(int), 0])
    micro = [a for a, b in zip(np.flatnonzero(e == 1), np.flatnonzero(e == -1)) if not filt_hit[a:b].any()]
    return t, v, mask, frac, np.array(micro, int)


fig, axs = plt.subplots(1, 2, figsize=(11, 3.6), sharey=True)
for j, (ax, (title, name)) in enumerate(zip(axs, (("(a) Air in the OA cell", TRIALS[4][2]),
                                                  ("(b) After clearing the air", TRIALS[5][2])))):
    t, v, mask, frac, micro = load(name)
    edges = np.diff(np.r_[0, mask.astype(int), 0])
    for k, (a, b) in enumerate(zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1))):
        ax.axvspan(t[a], t[min(b, len(t) - 1)], color=ms.ORANGE, alpha=0.25, lw=0,
                   label="Macrobubble (counted)" if k == 0 else None)
    ax.plot(t, v, color=ms.BLUE, lw=0.6, label="OA cell (raw)")
    ax.plot(t[micro], v[micro], "o", ms=3.5, mfc="none", mec="k", mew=0.8,
            label="Microbubble (removed, not counted)")
    ax.set_title(f"{title}: {frac:.1%} marked, {len(micro)} microbubbles", fontsize=10)
    ax.set_xlabel("Time (s)")
    ax.set_xlim(0, 45)
    ax.set_ylim(1.8, 4.0)
    if j == 0:
        ax.set_ylabel("OA cell (V)")
        handles, labels = ax.get_legend_handles_labels()
    else:
        ax.legend(handles, labels, loc="lower right", fontsize=9)
fig.tight_layout()
fig.savefig(HERE / "fig_bubble_detection.png")
print("wrote results/fig_bubble_detection.png")
