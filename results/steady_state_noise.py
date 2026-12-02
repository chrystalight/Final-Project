"""Noise analysis of the 60 s steady-state trial (pump on, no dye, 1 Dec 18:24).
Run from the project folder:  python results/steady_state_noise.py
Writes results/steady_state_noise.png and results/steady_state_noise.csv."""
import csv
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
t, _, _ = ia.read_trace(F)
t = np.array(t)
dt = np.diff(t)
rate = 1 / np.median(dt)
fc = ia.load_flow_calibration(ia.default_flow_calibration_paths())
K_HALL = 0.764  # Hall pulses/s per mL/min, median over the 22 injection trials (mass_balance_test.py)
LSB = {"ads_A0_V": 0.125e-3, "ads_A1_V": 0.125e-3, "ads_A2_V": 0.1875e-3, "ads_A3_V": 0.1875e-3}


def k_of(seconds):
    return max(1, round(seconds * rate))


def odd(seconds):
    return 2 * round(seconds * rate / 2) + 1


def pipeline(v):
    """The optical-cell conditioning used for every trial: 0.1 s median, 2 s median, 0.5 s mean."""
    v = ia.median_filter(list(v), odd(ia.MEDIAN_S))
    v = ia.median_filter(v, odd(ia.BUBBLE_S))
    return np.array(ia.moving_average(v, k_of(ia.SMOOTH_S)))


def detrend(y):
    p = np.polyfit(t, y, 1)
    return y - np.polyval(p, t), p[0]


def allan(y, taus):
    """Overlapping Allan deviation of y (uniformly sampled at `rate`) at averaging times taus."""
    out = []
    for tau in taus:
        m = k_of(tau)
        if 2 * m >= len(y):
            out.append(np.nan)
            continue
        c = np.concatenate([[0], np.cumsum(y)])
        avg = (c[m:] - c[:-m]) / m
        d = avg[m:] - avg[:-m]
        out.append(math.sqrt(0.5 * np.mean(d ** 2)))
    return np.array(out)


def psd(y):
    """Welch PSD, 8 s Hann segments, 50% overlap."""
    n = int(8 * rate)
    w = np.hanning(n)
    segs = [y[i:i + n] - np.mean(y[i:i + n]) for i in range(0, len(y) - n + 1, n // 2)]
    p = np.mean([np.abs(np.fft.rfft(s * w)) ** 2 for s in segs], axis=0) / (rate * np.sum(w ** 2))
    return np.fft.rfftfreq(n, 1 / rate), 2 * p


# ---- signals in physical units ----
sig = {}
for name, col in [("OA cell (A1)", "ads_A1_V"), ("ICA cell (A0)", "ads_A0_V")]:
    v = np.array(inp[col])
    i0 = np.mean(v[t < 5])
    sig[name] = dict(col=col, unit="absorbance", raw=np.log10(i0 / v), filt=np.log10(i0 / pipeline(v)),
                     det=None, volts=v)
for name, col in [("OA pressure (A2)", "ads_A2_V"), ("ICA pressure (A3)", "ads_A3_V")]:
    v = np.array(inp[col])
    q = fc.slope * (v - np.mean(v))  # flow deviation, mL/min (same sensor model on both branches)
    sig[name] = dict(col=col, unit="mL/min", raw=q, volts=v,
                     filt=np.array(ia.moving_average(list(q), k_of(ia.FLOW_SMOOTH_S))))
h = np.array(inp["hall_pulses"])
hr = np.gradient(h, t)  # instantaneous pulse rate, pulses/s
win = k_of(1.0)
hr1 = np.array(ia.moving_average(list(hr), win))
sig["Inlet Hall"] = dict(col="hall_pulses", unit="mL/min", raw=(hr - hr.mean()) / K_HALL,
                         filt=(hr1 - hr1.mean()) / K_HALL, volts=None)

rows = []
print(f"{len(t)} samples over {t[-1] - t[0]:.1f} s, {rate:.1f} Hz (dt jitter sd {np.std(dt) * 1000:.1f} ms)")
print(f"Hall: {(h[-1] - h[0]) / (t[-1] - t[0]):.1f} pulses/s mean -> {(h[-1] - h[0]) / (t[-1] - t[0]) / K_HALL:.0f} mL/min")
for name, s in sig.items():
    raw_d, slope = detrend(s["raw"])
    filt_d, _ = detrend(s["filt"])
    det = np.array(ia.moving_average(list(s["filt"]), k_of(ia.DETECT_S))) if "cell" in name else None
    row = dict(signal=name, unit=s["unit"], raw_sd=np.std(raw_d), filt_sd=np.std(filt_d),
               drift_per_min=slope * 60, p2p_filt=np.ptp(filt_d))
    if s["volts"] is not None:
        row.update(mean_V=np.mean(s["volts"]), sd_V=np.std(detrend(s["volts"])[0]),
                   sd_LSB=np.std(detrend(s["volts"])[0]) / LSB[s["col"]])
    if det is not None:
        row["detect_sd"] = np.std(detrend(det)[0])
        row["LOD_3sd"] = 3 * row["detect_sd"]
    rows.append(row)
    print(f"{name:18} raw sd {row['raw_sd']:.5f}  filtered sd {row['filt_sd']:.5f} {s['unit']}  "
          f"drift {row['drift_per_min']:+.5f}/min  "
          + (f"mean {row['mean_V']:.4f} V  sd {row['sd_V'] * 1000:.2f} mV = {row['sd_LSB']:.1f} LSB  " if "mean_V" in row else "")
          + (f"1.5 s detect sd {row['detect_sd']:.5f}, LOD {row['LOD_3sd']:.4f} A" if det is not None else ""))

# dominant frequency in each flow signal
for name in ["OA pressure (A2)", "ICA pressure (A3)", "Inlet Hall"]:
    f, p = psd(sig[name]["raw"])
    sel = f > 0.2
    print(f"{name}: strongest line at {f[sel][np.argmax(p[sel])]:.2f} Hz")

with open(HERE / "steady_state_noise.csv", "w", newline="") as fh:
    keys = ["signal", "unit", "mean_V", "sd_V", "sd_LSB", "raw_sd", "filt_sd", "detect_sd", "LOD_3sd",
            "drift_per_min", "p2p_filt"]
    w = csv.DictWriter(fh, keys)
    w.writeheader()
    for r in rows:
        w.writerow({k: (f"{r[k]:.6g}" if isinstance(r.get(k), float) else r.get(k, "")) for k in keys})

# ---- figure ----
COL = {"OA cell (A1)": "#1f8a9a", "ICA cell (A0)": "#7a3db8", "OA pressure (A2)": "#1f8a9a",
       "ICA pressure (A3)": "#7a3db8", "Inlet Hall": "#444444"}
fig = plt.figure(figsize=(13, 8.5))
gs = fig.add_gridspec(5, 2, width_ratios=[1.5, 1], hspace=0.45, wspace=0.25)
for k, (name, s) in enumerate(sig.items()):
    ax = fig.add_subplot(gs[k, 0])
    ax.plot(t, s["raw"] - np.mean(s["raw"]), color=COL[name], alpha=0.25, lw=0.6, label="raw")
    ax.plot(t, s["filt"] - np.mean(s["filt"]), color=COL[name], lw=1.6, label="filtered")
    r = rows[k]
    ax.set_title(f"{name}: raw sd {r['raw_sd']:.2g}, filtered sd {r['filt_sd']:.2g} {s['unit']}",
                 fontsize=9, loc="left")
    ax.set_ylabel(s["unit"], fontsize=8)
    ax.tick_params(labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    if k < 4:
        ax.set_xticklabels([])
    if name == "ICA cell (A0)":
        ax.annotate("bubble steps (1-2 s, survive the 2 s median)", xy=(17.2, -0.008), xytext=(21, 0.014),
                    fontsize=8, color="0.3", arrowprops=dict(arrowstyle="->", color="0.5", lw=0.8))
    if name == "OA cell (A1)":
        ax.text(60, -0.009, "spikes: bubbles, removed by the medians", fontsize=8, color="0.3", ha="right")
ax.set_xlabel("time (s), pump on, no dye")

right = gs[:, 1].subgridspec(2, 1, hspace=0.35, height_ratios=[1, 1.4])
ax = fig.add_subplot(right[0])
for name in ["OA pressure (A2)", "ICA pressure (A3)", "Inlet Hall"]:
    f, p = psd(sig[name]["raw"])
    ax.semilogy(f[1:], p[1:], color=COL[name], lw=1, ls="--" if "ICA" in name else "-", label=name)
ax.set_xlabel("frequency (Hz)")
ax.set_ylabel("PSD ((mL/min)² / Hz)")
ax.set_title("Flow-signal spectra", fontsize=10, loc="left")
ax.legend(fontsize=8, frameon=False)
ax.spines[["top", "right"]].set_visible(False)

ax = fig.add_subplot(right[1])
taus = np.logspace(math.log10(1 / rate), math.log10(t[-1] / 3), 30)
for name in ["OA cell (A1)", "ICA cell (A0)"]:
    ax.loglog(taus, allan(sig[name]["raw"], taus), color=COL[name], lw=1.6, label=name)
ref = allan(sig["OA cell (A1)"]["raw"], taus)[0]
ax.loglog(taus, ref * (taus / taus[0]) ** -0.5, color="0.6", lw=0.8, ls=":", label="white noise (τ$^{-1/2}$)")
for tau, lab in [(ia.SMOOTH_S, "0.5 s"), (ia.DETECT_S, "1.5 s detect")]:
    ax.axvline(tau, color="0.75", lw=0.8)
    ax.text(tau, ax.get_ylim()[1], lab, fontsize=7, rotation=90, va="top", ha="right", color="0.4")
ax.set_xlabel("averaging time τ (s)")
ax.set_ylabel("Allan deviation (absorbance)")
ax.set_title("Optical cells: how much averaging helps", fontsize=10, loc="left")
ax.legend(fontsize=8, frameon=False)
ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Steady-state noise: 60 s, pump on, no dye (1 Dec 18:24)", x=0.01, ha="left", fontsize=12)
fig.savefig(HERE / "steady_state_noise.png", dpi=150, bbox_inches="tight")
print("wrote steady_state_noise.png")


# ---- histograms: raw (top) vs filtered (bottom), detrended, with a Gaussian of the same sd ----
def moments(y):
    z = (y - y.mean()) / y.std()
    return np.mean(z ** 3), np.mean(z ** 4) - 3


fig, axes = plt.subplots(2, 5, figsize=(16, 6.2))
for k, (name, s) in enumerate(sig.items()):
    for row, key in enumerate(["raw", "filt"]):
        ax = axes[row, k]
        y, _ = detrend(s[key])
        sd = y.std()
        lim = max(4 * sd, np.percentile(np.abs(y), 99.5))
        bins = np.linspace(-lim, lim, 50 if row == 0 else 30)
        ax.hist(np.clip(y, -lim, lim), bins=bins, density=True, color=COL[name],
                alpha=0.35 if row == 0 else 0.8, edgecolor="none")
        g = np.linspace(-lim, lim, 300)
        ax.plot(g, np.exp(-0.5 * (g / sd) ** 2) / (sd * math.sqrt(2 * math.pi)), color="0.2", lw=1)
        sk, ku = moments(y)
        ax.text(0.03, 0.97, f"sd {sd:.2g}\nskew {sk:+.1f}\nexcess kurt {ku:+.1f}", transform=ax.transAxes,
                fontsize=8, va="top", color="0.25")
        ax.set_yticks([])
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4, symmetric=True))
        ax.tick_params(labelsize=8)
        ax.spines[["top", "right", "left"]].set_visible(False)
        if row == 0:
            ax.set_title(name, fontsize=10)
        else:
            ax.set_xlabel(s["unit"], fontsize=8)
axes[0, 0].set_ylabel("raw", fontsize=10)
axes[1, 0].set_ylabel("filtered", fontsize=10)
fig.suptitle("Steady-state noise distributions (detrended, edge bars hold everything beyond); "
             "black line: Gaussian with the same sd",
             x=0.01, ha="left", fontsize=12)
fig.tight_layout()
fig.savefig(HERE / "steady_state_noise_hist.png", dpi=150, bbox_inches="tight")
print("wrote steady_state_noise_hist.png")
for name, s in sig.items():
    for key in ["raw", "filt"]:
        y, _ = detrend(s[key])
        sk, ku = moments(y)
        print(f"{name:18} {key:4} sd {y.std():.3g}  skew {sk:+.2f}  excess kurtosis {ku:+.2f}")
