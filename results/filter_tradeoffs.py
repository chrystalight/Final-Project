"""What the filters cost and buy: step response and lag (live vs offline), peak loss on real pulses,
baseline noise and SNR across the 22 small-catheter injections, ADC resolution.
Run from the project folder:  python results/filter_tradeoffs.py   (writes filter_tradeoffs.png)"""
import glob
import math
import re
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

FS = 37.0


def odd(s):
    return 2 * round(s * FS / 2) + 1


def offline(v):  # analyze(): 0.1 s median, 2 s median, centred 0.5 s mean
    v = ia.median_filter(list(v), odd(ia.MEDIAN_S))
    v = ia.median_filter(v, odd(ia.BUBBLE_S))
    return np.array(ia.moving_average(v, round(ia.SMOOTH_S * FS)))


def live_edge(v):
    """What the live plot shows at the newest sample: LiveProcessor's 0.1 s median and 0.5 s mean,
    with only past samples available (the centred windows are cut off at 'now')."""
    hm, hs = round(ia.MEDIAN_S * FS / 2), round(ia.SMOOTH_S * FS) // 2
    v = list(v)
    med = [sorted(v[max(0, i - hm):i + 1])[len(v[max(0, i - hm):i + 1]) // 2] for i in range(len(v))]
    return np.array([statistics.fmean(med[max(0, i - hs):i + 1]) for i in range(len(v))])


def rise(t, y, t0):
    """10-90% rise time and the delay of the 50% point after a unit step at t0."""
    lo, mid, hi = (t[np.argmax(y >= x)] for x in (0.1, 0.5, 0.9))
    return hi - lo, mid - t0


# ---- 1. step and synthetic pulse ----
t = np.arange(int(30 * FS)) / FS
step = (t >= 10).astype(float)
print("unit step at 10 s:")
for name, f in [("offline chain", offline), ("live display", live_edge)]:
    r, d = rise(t, f(step), 10)
    print(f"  {name:14} 10-90% rise {r:.2f} s, 50% point delayed {d:+.2f} s")
det = np.array(ia.moving_average(list(offline(step)), round(ia.DETECT_S * FS)))
r, d = rise(t, det, 10)
print(f"  {'detection':14} 10-90% rise {r:.2f} s, 50% point delayed {d:+.2f} s")

# gamma-variate dye pulse, rise ~3 s, like the OA pulses
tp = np.clip(t - 8, 0, None)
pulse = (tp / 3) ** 2 * np.exp(2 - 2 * tp / 3)
pulse /= pulse.max()
for name, f in [("offline chain", offline), ("live display", live_edge)]:
    y = f(pulse)
    print(f"  synthetic pulse through {name}: peak {y.max():.3f} (loss {1 - y.max():.1%}), "
          f"peak time shift {t[np.argmax(y)] - t[np.argmax(pulse)]:+.2f} s")

# ---- 2. real trials ----
cp = ia.default_calibration_paths()
CAL = {"A0": ia.load_calibration(cp, "A0"), "A1": ia.load_calibration(cp, "A1")}
rows = []
for f in sorted(glob.glob(str(HERE.parent / "injection_data" / "*aim-*[0-9].csv"))):
    m = re.search(r"inject_([\d.]+)mLdye_aim-(\w+)_(\d+)-(\d+)", f)
    if m[4][:4] >= "2250":
        continue  # large catheter
    inp = ia.read_trace_inputs(f)
    tt, _, _ = ia.read_trace(f)
    for cell, col, c in [("OA", "ads_A1_V", "A1"), ("ICA", "ads_A0_V", "A0")]:
        r = ia.analyze(tt, inp[col], CAL[c], float(m[1]))
        v = np.array(inp[col])
        b = r["baseline_end"]
        light = ia.median_filter(list(v), odd(ia.MEDIAN_S))
        a_light = np.log10(r["I0_V"] / np.maximum(light, 1e-6))
        a_full = np.array(r["A"])
        rows.append(dict(cell=cell, aim=m[2], time=m[4][:4], gain=r["gain_mode"], sig=r["sigma_detect_A"],
                         peak_light=a_light[b + 1:].max(), peak_full=a_full[b + 1:].max(),
                         raw_sd=np.std(np.log10(r["I0_V"] / np.maximum(v[:b + 1], 1e-6))),
                         t=np.array(tt), raw=np.log10(r["I0_V"] / np.maximum(v, 1e-6)), full=a_full,
                         live=np.log10(r["I0_V"] / np.maximum(live_edge(v), 1e-6))))

print("\nbaseline noise (1.5 s detection mean, detrended), by cell and gain mode:")
for cell in ["OA", "ICA"]:
    for g in ["normal", "low"]:
        s = [r["sig"] for r in rows if r["cell"] == cell and r["gain"] == g]
        rs = [r["raw_sd"] for r in rows if r["cell"] == cell and r["gain"] == g]
        if s:
            print(f"  {cell:3} {g:6} n={len(s):2}  raw sd median {statistics.median(rs):.4f}  "
                  f"detect sd median {statistics.median(s):.5f} (range {min(s):.5f}-{max(s):.5f})")

oa_hit = [r for r in rows if r["cell"] == "OA" and r["aim"] != "ICA" and r["gain"] == "normal"]
snr = [r["peak_full"] / r["sig"] for r in oa_hit]
loss = [1 - r["peak_full"] / r["peak_light"] for r in oa_hit]
print(f"\nOA cell, dye aimed at OA or both, normal gain (n={len(oa_hit)}):")
print(f"  peak / detection noise: median {statistics.median(snr):.0f} (range {min(snr):.0f}-{max(snr):.0f})"
      f" = {20 * math.log10(statistics.median(snr)):.0f} dB")
print(f"  peak lost to the 2 s median + 0.5 s mean (vs 0.1 s median only): median {statistics.median(loss):.1%}"
      f" (range {min(loss):.1%} to {max(loss):.1%})")

# ---- 3. ADC resolution ----
print("\nADS1115 resolution:")
for name, fsr, sd in [("optical (GAIN_ONE, +/-4.096 V)", 8.192, 2.02e-3), ("pressure (GAIN_TWOTHIRDS, +/-6.144 V), after the 1 s mean (raw sd is real pump ripple)", 12.288, 1.72 / 479)]:
    lsb = fsr / 2 ** 16
    print(f"  {name}: LSB {lsb * 1e3:.4f} mV, quantization noise LSB/sqrt12 = {lsb / math.sqrt(12) * 1e3:.4f} mV; "
          f"measured raw sd {sd * 1e3:.2f} mV -> ENOB {math.log2(fsr / (sd * math.sqrt(12))):.1f} bits")

# ---- figure ----
fig, axs = plt.subplots(1, 3, figsize=(15, 4.4), gridspec_kw=dict(width_ratios=[1, 1, 1.3]))
ax = axs[0]
ax.plot(t, step, color="0.75", lw=2, label="input step")
ax.plot(t, offline(step), color="#0b1f4b", lw=2, label="offline (zero-phase)")
ax.plot(t, live_edge(step), color="#d10f58", lw=1.6, ls="--", label="live display (as first drawn)")
ax.plot(t, det, color="#2457d6", lw=1.4, label="+1.5 s detection mean")
ax.set_xlim(8, 12.5)
ax.set_title("Step response", loc="left", fontsize=11)
ax.set_xlabel("time (s)")
ax.legend(fontsize=8, frameon=False)
ax = axs[1]
ax.plot(t, pulse, color="0.75", lw=2.4, label="dye pulse (synthetic)")
ax.plot(t, offline(pulse), color="#0b1f4b", lw=1.6, label="offline")
ax.plot(t, live_edge(pulse), color="#d10f58", lw=1.4, ls="--", label="live display")
ax.set_xlim(5, 25)
ax.set_title("A seconds-long pulse passes almost untouched", loc="left", fontsize=11)
ax.set_xlabel("time (s)")
ax.legend(fontsize=8, frameon=False)
ax = axs[2]
ex = max(oa_hit, key=lambda r: r["raw_sd"])
ax.plot(ex["t"], ex["raw"], color="0.75", lw=0.6, label="raw")
ax.plot(ex["t"], ex["live"], color="#d10f58", lw=1.1, label="live display")
ax.plot(ex["t"], ex["full"], color="#0b1f4b", lw=2, label="offline")
ax.set_ylim(min(-0.02, np.percentile(ex["raw"], 0.5)), ex["peak_light"] * 1.25)
ax.set_title(f"OA cell, noisiest baseline ({ex['time'][:2]}:{ex['time'][2:]}, aim {ex['aim']})", loc="left", fontsize=11)
ax.set_xlabel("time (s)")
ax.set_ylabel("absorbance")
ax.legend(fontsize=8, frameon=False)
for a in axs:
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "filter_tradeoffs.png", dpi=150)
print("wrote filter_tradeoffs.png")
