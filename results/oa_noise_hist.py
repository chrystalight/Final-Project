"""OA cell noise histogram, raw vs filtered, from the 60 s no-dye steady-state trial (1 Dec 18:24).
Same pipeline and detrending as steady_state_noise.py. Writes results/oa_noise_hist.png.
    python results/oa_noise_hist.py"""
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

F = HERE.parent / "steady state trial" / "not_quite_10_min.csv"
inp = ia.read_trace_inputs(F)
t = np.array(ia.read_trace(F)[0])
rate = 1 / np.median(np.diff(t))
odd = lambda s: 2 * round(s * rate / 2) + 1
v = np.array(inp["ads_A1_V"])
i0 = v[t < 5].mean()
f = ia.median_filter(list(v), odd(ia.MEDIAN_S))
f = ia.median_filter(f, odd(ia.BUBBLE_S))
f = np.array(ia.moving_average(f, max(1, round(ia.SMOOTH_S * rate))))
raw, filt = np.log10(i0 / v), np.log10(i0 / f)


def detrend(y):
    return y - np.polyval(np.polyfit(t, y, 1), t)


def moments(y):
    z = (y - y.mean()) / y.std()
    return np.mean(z ** 3), np.mean(z ** 4) - 3


LIM = 0.003
bins = np.linspace(-LIM, LIM, 61)
fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharex=True)
for ax, y, lab, col, a in ((axs[0], detrend(raw), "Raw", "#9aa5c4", 0.9), (axs[1], detrend(filt), "Filtered", "#1f8a9a", 0.9)):
    sd = y.std()
    sk, ku = moments(y)
    ax.hist(np.clip(y, -LIM, LIM) * 1000, bins=bins * 1000, density=True, color=col, alpha=a, edgecolor="none")
    g = np.linspace(-LIM, LIM, 400)
    ax.plot(g * 1000, np.exp(-0.5 * (g / sd) ** 2) / (sd * math.sqrt(2 * math.pi)) / 1000, color="0.15", lw=1.3,
            label="Gaussian, same sd")
    ax.set_title(f"{lab}: sd {sd * 1000:.2f}×10⁻³,  excess kurtosis {ku:+.1f}", loc="left", fontsize=11)
    ax.set_xlabel("absorbance deviation (×10⁻³)")
    ax.set_yticks([])
    ax.spines[["top", "right", "left"]].set_visible(False)
axs[0].legend(fontsize=8, frameon=False, loc="upper right")
fig.suptitle("OA cell noise, 60 s with no dye (1 Dec): bubble spikes gone after filtering", x=0.01, ha="left",
             fontsize=12, fontweight="bold")
fig.tight_layout()
fig.savefig(HERE / "oa_noise_hist.png", dpi=160)
for lab, y in (("raw", detrend(raw)), ("filtered", detrend(filt))):
    print(lab, "sd %.2e  skew %+.2f  excess kurtosis %+.2f" % (y.std(), *moments(y)))
print("wrote results/oa_noise_hist.png")
