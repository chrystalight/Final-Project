"""Noise histograms: static (bubble-free dilution series, 30 Nov) against flowing (pump on, no dye,
1 Dec 18:24 steady-state run), for each optical cell. Each recording is detrended and expressed
in absorbance. Writes results/optical_noise_compare.png.
    python results/optical_noise_compare.py"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SESSION = ROOT / "calibration_data" / "dilution_series_20261130-133439"
FLOW = ROOT / "steady state trial" / "A1_inject_unknownmLdye_20261201-182453.csv"
C_STATIC, C_FLOW = "#0b1f4b", "#c0662b"


def resid_A(t, v, deg):
    """Absorbance about a polynomial trend, refitted without outliers (bubbles) so they
    don't pull the trend."""
    keep = np.ones(len(v), bool)
    for _ in range(5):
        A = -np.log10(v / np.polyval(np.polyfit(t[keep], v[keep], deg), t))
        s = 1.4826 * np.median(np.abs(A[keep] - np.median(A[keep])))
        keep = np.abs(A) < 3 * s
    return A


static = {"OA": [], "ICA": []}
for r in csv.DictReader(open(SESSION / "opt101_calibration_summary.csv", newline="")):
    ch = {"A0": "ICA", "A1": "OA"}[r["channel"]]
    if ch == "ICA" and float(r["dye_fraction"]) == 0:
        continue
    d = list(csv.DictReader(open(SESSION / r["file"], newline="")))
    t = np.array([float(x["time_s"]) for x in d])
    v = np.array([float(x["voltage_V"]) for x in d])
    static[ch].append(resid_A(t, v, 1))
static = {k: np.concatenate(v) for k, v in static.items()}

rows = list(csv.DictReader(open(FLOW, newline="")))
t = np.array([float(r["time_s"]) for r in rows])
flow = {ch: resid_A(t, np.array([float(r[col]) for r in rows]), 2)
        for ch, col in (("ICA", "ads_A0_V"), ("OA", "ads_A1_V"))}


def stats(A):
    s = 1.4826 * np.median(np.abs(A - np.median(A)))
    k = ((A - A.mean()) ** 4).mean() / A.var() ** 2
    return s, k, np.mean(A < -5 * s), np.mean(A > 5 * s)


fig, axs = plt.subplots(1, 2, figsize=(11, 3.9))
for ax, ch, lab in ((axs[0], "OA", "a"), (axs[1], "ICA", "b")):
    lim = np.percentile(np.abs(flow[ch]), 99.95) * 1.05
    bins = np.linspace(-lim, lim, 121)
    for A, c, name in ((static[ch], C_STATIC, "Static"), (flow[ch], C_FLOW, "Flowing")):
        ax.hist(A, bins=bins, density=True, histtype="stepfilled", alpha=0.55, color=c, label=name)
        s, k, lo, hi = stats(A)
        print(f"{ch} {name:8s} n {len(A):6d} | robust sigma_A {s:.5f} | kurtosis {k:6.1f} | "
              f"below -5 sigma {lo:.2%} | above +5 sigma {hi:.2%}")
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    ax.set_xlabel("Absorbance noise")
    ax.set_ylabel("Density")
    ax.set_title(f"({lab}) {ch} cell", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=8.5)
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "optical_noise_compare.png", dpi=160)
print("wrote results/optical_noise_compare.png")
