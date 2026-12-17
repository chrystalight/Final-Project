"""Fig 12 in volts: optical noise histograms with Gaussian fits, static (top) and flowing (bottom),
as the raw-voltage residual about each recording's trend (straight line for the static recordings,
quadratic for the 60 s flowing run), refitted without outliers (bubbles). Same recordings as
report_figures.py's fig_optical_noise_hist.png. Writes results/fig_optical_noise_hist_volts.png.
    python results/fig_optical_noise_volts.py"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import matlab_style as ms

ms.use()
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SESSION = ROOT / "calibration_data" / "dilution_series_20261130-133439"
STEADY = ROOT / "steady state trial" / "A1_inject_unknownmLdye_20261201-182453.csv"


def rows_of(path):
    return list(csv.DictReader(open(path, newline="")))


def col(rows, k):
    return np.array([float(r[k]) if r[k] not in ("", "nan") else np.nan for r in rows])


def robust_sd(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def detrend_mV(t, v, deg):
    """Voltage minus a polynomial trend, refitted without outliers, in mV."""
    keep = np.ones(len(v), bool)
    for _ in range(5):
        r = v - np.polyval(np.polyfit(t[keep], v[keep], deg), t)
        keep = np.abs(r) < 3 * robust_sd(r[keep])
    return 1000 * r


static = {"OA": [], "ICA": []}
for r in csv.DictReader(open(SESSION / "opt101_calibration_summary.csv", newline="")):
    ch = {"A0": "ICA", "A1": "OA"}[r["channel"]]
    if ch == "ICA" and float(r["dye_fraction"]) == 0:
        continue                                   # the one static recording with outliers
    d = rows_of(SESSION / r["file"])
    static[ch].append(detrend_mV(col(d, "time_s"), col(d, "voltage_V"), 1))
static = {k: np.concatenate(v) for k, v in static.items()}
sr = rows_of(STEADY)
ts = col(sr, "time_s")
flowing = {"ICA": detrend_mV(ts, col(sr, "ads_A0_V"), 2), "OA": detrend_mV(ts, col(sr, "ads_A1_V"), 2)}

print("OPTICAL NOISE (mV)")
fig, axs = plt.subplots(2, 2, figsize=(9, 6.2))
for i, (name, src) in enumerate((("Static", static), ("Flowing", flowing))):
    for j, ch in enumerate(("OA", "ICA")):
        ax = axs[i, j]
        x = src[ch]
        s, m = robust_sd(x), np.median(x)
        lim = max(6 * s, np.percentile(np.abs(x - m), 99.9)) if name == "Flowing" else 5 * x.std()
        bins = np.linspace(m - lim, m + lim, 61)
        ms.hist(ax, x, bins)
        xx = np.linspace(bins[0], bins[-1], 400)
        w = bins[1] - bins[0]
        ax.plot(xx, len(x) * w * np.exp(-0.5 * ((xx - m) / s) ** 2) / (s * np.sqrt(2 * np.pi)),
                color=ms.ORANGE, lw=1.5)
        ax.set_title(f"{name}, {ch} cell")
        ax.set_xlabel("Voltage about trend (mV)")
        ax.set_ylabel("Count")
        print(f"  {name:8s} {ch:3s}: n {len(x):6d}, sd {x.std():.3f} mV, Gaussian-fit sd {s:.3f} mV, "
              f"outside 5 sd {np.mean(np.abs(x - m) > 5 * s):.2%}")
axs[0, 0].legend(axs[0, 0].patches[:1] + axs[0, 0].lines[:1], ["Measured", "Gaussian fit"], loc="upper right")
fig.tight_layout()
fig.savefig(HERE / "fig_optical_noise_hist_volts.png")
print("wrote results/fig_optical_noise_hist_volts.png")
