"""Optical-cell filtering on bubble-free data: noise histogram, noise model and filter performance.
Noise comes from the static dilution-series recordings (30 Nov, 10 s each, fluid at rest, so no
bubbles and no pump). The ICA blank is left out: it is the one recording with outliers (kurtosis 10).
Filter performance is tested on simulated dye pulses with this recorded noise added, decimated to the
37 Hz rate of the injection recordings and added in volts to a 0.25 V baseline (injection day). Uses the same filter functions as injection_analysis.
(results/optical_filtering.py is the same analysis on flowing data, bubbles included.)
    python results/optical_filtering_clean.py
Writes results/optical_noise_clean.png and results/optical_filter_performance_clean.png."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
import injection_analysis as ia  # noqa: E402

LIMIT = 0.0157                       # reflux limit (absorbance)
FS = 36.9                            # injection recordings, Hz
LSB = 125e-6                         # ADS1115 at +-4.096 V
C = {"OA": "#0b1f4b", "ICA": "#c0662b"}
GREY = "#9a9a9a"
SESSION = ROOT / "calibration_data" / "dilution_series_20261130-133439"

# ---------- load: residual about a straight line, per recording ----------
rec = {"OA": [], "ICA": []}
for r in csv.DictReader(open(SESSION / "opt101_calibration_summary.csv", newline="")):
    ch = {"A0": "ICA", "A1": "OA"}[r["channel"]]
    if ch == "ICA" and float(r["dye_fraction"]) == 0:
        continue
    d = list(csv.DictReader(open(SESSION / r["file"], newline="")))
    t = np.array([float(x["time_s"]) for x in d])
    v = np.array([float(x["voltage_V"]) for x in d])
    trend = np.polyval(np.polyfit(t, v, 1), t)
    rec[ch].append(dict(t=t, v=v, rel=v / trend - 1, V=v.mean(), fs=(len(t) - 1) / (t[-1] - t[0])))


def robust_sd(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


print("NOISE (static, bubble-free)")
noise37 = {}
for ch, rs in rec.items():
    A = np.concatenate([-np.log10(1 + x["rel"]) for x in rs])
    sV = np.array([np.std(x["rel"]) * x["V"] for x in rs])
    Vs = np.array([x["V"] for x in rs])
    sk = ((A - A.mean()) ** 3).mean() / A.std() ** 3
    ku = ((A - A.mean()) ** 4).mean() / A.var() ** 2
    lag1 = np.mean([np.corrcoef(x["rel"][:-1], x["rel"][1:])[0, 1] for x in rs])
    slope = np.polyfit(np.log(Vs), np.log(sV), 1)[0]
    print(f"  {ch}: {len(rs)} recordings, {len(A)} samples at {rs[0]['fs']:.0f} Hz, V {Vs.min():.2f}-{Vs.max():.2f} V")
    print(f"     sigma_A {A.std():.5f} (robust {robust_sd(A):.5f}), skew {sk:+.2f}, kurtosis {ku:.2f}, "
          f"beyond 3 sigma {np.mean(np.abs(A - A.mean()) > 3 * A.std()):.2%} (Gaussian 0.27%), lag-1 autocorr {lag1:.2f}")
    print(f"     sigma_V {sV.mean() * 1e3:.2f} mV ({sV.mean() / LSB:.1f} LSB, range {sV.min() * 1e3:.2f}-{sV.max() * 1e3:.2f}); "
          f"log-log slope of sigma_V on V {slope:+.2f} (0 = constant, 0.5 = shot noise)")
    # noise in volts (roughly constant in V, see slope), every 2nd sample: 78 Hz -> 39 Hz,
    # close to the 37 Hz injection rate
    noise37[ch] = np.concatenate([(x["rel"] * x["V"])[::2] for x in rs])
    print(f"     lag-1 autocorr at 39 Hz {np.mean([np.corrcoef((x['rel'])[::2][:-1], (x['rel'])[::2][1:])[0, 1] for x in rs]):.2f}")

# ---------- figure 1: histograms + spectrum ----------
fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
for ax, ch, lab in ((axs[0], "OA", "a"), (axs[1], "ICA", "b")):
    A = np.concatenate([-np.log10(1 + x["rel"]) for x in rec[ch]])
    s = A.std()
    bins = np.linspace(-5 * s, 5 * s, 61)
    ax.hist(A, bins=bins, color=C[ch], alpha=0.75, label="Measured")
    xx = np.linspace(-5 * s, 5 * s, 400)
    ax.plot(xx, len(A) * (bins[1] - bins[0]) * np.exp(-0.5 * (xx / s) ** 2) / (s * np.sqrt(2 * np.pi)),
            color="k", lw=1.4, label=f"Gaussian, σ = {s:.5f}")
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    ax.set_xlabel("Absorbance noise")
    ax.set_ylabel("Samples")
    ax.set_title(f"({lab}) {ch} cell", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=8.5)
ax = axs[2]
for ch in ("OA", "ICA"):
    ps = []
    for x in rec[ch]:
        A = -np.log10(1 + x["rel"])
        seg = 512
        win = np.hanning(seg)
        for i in range(0, len(A) - seg + 1, seg // 2):
            y = (A[i:i + seg] - A[i:i + seg].mean()) * win
            ps.append(np.abs(np.fft.rfft(y)) ** 2 / (x["fs"] * (win ** 2).sum()) * 2)
    f = np.fft.rfftfreq(512, 1 / rec[ch][0]["fs"])
    ax.loglog(f[1:], np.mean(ps, 0)[1:], color=C[ch], lw=1.3, label=ch)
ax.axvline(1 / ia.SMOOTH_S, color=GREY, ls=":", lw=1.2, label="0.5 s mean, first zero")
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("PSD (A²/Hz)")
ax.set_title("(c)", loc="left", fontsize=11)
ax.legend(frameon=False, fontsize=8.5)
for a in axs:
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "optical_noise_clean.png", dpi=160)

# ---------- filters ----------
K_MED1 = 2 * round(ia.MEDIAN_S * FS / 2) + 1
K_MED2 = 2 * round(ia.BUBBLE_S * FS / 2) + 1
K_MEAN = max(1, round(ia.SMOOTH_S * FS))
K_DET = max(1, round(ia.DETECT_S * FS))
CHAINS = {
    "Raw": [],
    "0.1 s median": ["med1"],
    "+ 2 s median": ["med1", "med2"],
    "+ 0.5 s mean (full chain)": ["med1", "med2", "mean"],
    "+ 1.5 s detection mean": ["med1", "med2", "mean", "det"],
}


def run_chain(v, steps):
    v = list(v)
    for s in steps:
        k = {"med1": K_MED1, "med2": K_MED2, "mean": K_MEAN, "det": K_DET}[s]
        v = ia.median_filter(v, k) if s.startswith("med") else ia.moving_average(v, k)
    return np.array(v)


def absorbance(v, t, base_s=5.0):
    return np.log10(v[t < base_s].mean() / np.clip(v, 1e-6, None))


def spill(A, t, tb=12.0):
    """As in make_figures.ica_spill: quadratic drift fitted away from the bolus, then the
    largest residual within 4 s of it. On noise alone this is the false-reflux statistic."""
    out = (t < tb - 6) | (t > tb + 12)
    r = A - np.polyval(np.polyfit(t[out], A[out], 2), t)
    return r[(t >= tb - 4) & (t <= tb + 4)].max()


T = np.arange(0, 30, 1 / FS)
V0 = 0.25


def pulse(tm, peak=0.05, t0=11.0, alpha=3.0):
    x = np.clip((T - t0) / tm, 0, None)
    return peak * x ** alpha * np.exp(alpha * (1 - x))


def fwhm(a):
    above = np.where(a > a.max() / 2)[0]
    return (above[-1] - above[0]) / FS


true = pulse(4.4)
rng = np.random.default_rng(1)
N = 200
print(f"\nFILTER PERFORMANCE: {N} noise segments per cell at {FS} Hz; windows {K_MED1}, {K_MED2}, {K_MEAN}, {K_DET} samples")
print(f"  simulated pulse: peak A {true.max():.3f}, FWHM {fwhm(true):.1f} s, V0 {V0} V")
for ch in ("OA", "ICA"):
    nz_all = noise37[ch]
    out = {k: dict(sd=[], pk=[], dt=[], rmse=[], sp=[]) for k in CHAINS}
    for s in rng.integers(0, len(nz_all), N):
        nz = np.roll(nz_all, s)[:len(T)]
        for k, steps in CHAINS.items():
            An = absorbance(run_chain(V0 + nz, steps), T)
            out[k]["sd"].append(An[(T > 2) & (T < 28)].std())
            out[k]["sp"].append(spill(An, T))
            A = absorbance(run_chain(V0 * 10 ** (-true) + nz, steps), T)
            out[k]["pk"].append(A.max() - true.max())
            out[k]["dt"].append(T[A.argmax()] - T[true.argmax()])
            m = (T > 5) & (T < 28)
            out[k]["rmse"].append(np.sqrt(np.mean((A[m] - true[m]) ** 2)))
    print(f"  {ch} noise:")
    sd0 = np.mean(out["Raw"]["sd"])
    for k in CHAINS:
        o = {q: np.array(w) for q, w in out[k].items()}
        print(f"    {k:28s} SD {o['sd'].mean():.6f} ({sd0 / o['sd'].mean():4.1f}x) | peak error {o['pk'].mean():+.5f} ± {o['pk'].std():.5f} "
              f"| peak time {o['dt'].mean():+.2f} ± {o['dt'].std():.2f} s | RMSE {o['rmse'].mean():.5f} | "
              f"noise-only spill 95th pct {np.percentile(o['sp'], 95):.5f} ({LIMIT / np.percentile(o['sp'], 95):.0f}x below limit)")
print(f"  white-noise expectation for the 0.5 s mean alone: sqrt({K_MEAN}) = {np.sqrt(K_MEAN):.1f}x")

widths = np.linspace(0.12, 6.6, 50)
ret = {k: [] for k in CHAINS}
fw = []
for tm in widths:
    p = pulse(tm)
    fw.append(fwhm(p))
    for k, steps in CHAINS.items():
        ret[k].append(absorbance(run_chain(V0 * 10 ** (-p), steps), T).max() / p.max())
fw = np.array(fw)
print("\nPEAK RETAINED (no noise) at FWHM 1, 2, 4, 6 s:")
for k in CHAINS:
    print(f"  {k:28s}", "  ".join(f"{np.interp(w, fw, ret[k]):.0%}" for w in (1, 2, 4, 6)))

# ---------- figure 2 ----------
fig, axs = plt.subplots(1, 2, figsize=(11, 3.9))
ax = axs[0]
nz = np.roll(noise37["ICA"], 500)[:len(T)]
v = V0 * 10 ** (-true) + nz
ax.plot(T, absorbance(v, T), color=GREY, lw=0.7, label="Raw")
ax.plot(T, absorbance(run_chain(v, CHAINS["+ 0.5 s mean (full chain)"]), T), color=C["ICA"], lw=1.8, label="Filtered")
ax.plot(T, true, "k--", lw=1.1, label="True pulse")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Absorbance")
ax.set_title("(a)", loc="left", fontsize=11)
ax.legend(frameon=False, fontsize=8.5, loc="upper right")
ax = axs[1]
for k, c in (("Raw", GREY), ("0.1 s median", C["OA"]), ("+ 0.5 s mean (full chain)", C["ICA"])):
    lab = "Full chain" if k.startswith("+ 0.5") else k
    ax.plot(fw, np.array(ret[k]) * 100, color=c, lw=1.8, label=lab)
ax.axvspan(4.5, 8.5, color="#2e7d32", alpha=0.10, label="Real OA pulses")
ax.set_xlim(0, 9)
ax.set_ylim(0, 105)
ax.set_xlabel("Pulse FWHM (s)")
ax.set_ylabel("Peak retained (%)")
ax.set_title("(b)", loc="left", fontsize=11)
ax.legend(frameon=False, fontsize=8.5, loc="lower right")
for a in axs:
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "optical_filter_performance_clean.png", dpi=160)
print("\nwrote results/optical_noise_clean.png, results/optical_filter_performance_clean.png")
