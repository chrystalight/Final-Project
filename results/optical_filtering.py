"""Optical-cell filtering: noise histogram, noise spectrum and filter performance.
Noise comes from the 60 s steady-state run (pump on, no dye, 1 Dec 18:24) and the 5 s
baselines of the 1 Dec injection trials. Filter performance is tested on simulated dye
pulses with that recorded noise added. Uses the same filter functions as injection_analysis.
    python results/optical_filtering.py
Writes results/optical_noise.png and results/optical_filter_performance.png."""
import csv
import glob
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

LIMIT, THR = 0.0157, 0.036          # reflux limit and OA threshold (absorbance)
C_OA, C_ICA, GREY = "#0b1f4b", "#c0662b", "#9a9a9a"


def load(path):
    rows = list(csv.DictReader(open(path, newline="")))
    g = lambda k: np.array([float(r[k]) for r in rows])
    return g("time_s"), {"ICA": g("ads_A0_V"), "OA": g("ads_A1_V")}


t_ss, ss = load(ROOT / "steady state trial" / "A1_inject_unknownmLdye_20261201-182453.csv")
FS = (len(t_ss) - 1) / (t_ss[-1] - t_ss[0])
K_MED1 = 2 * round(ia.MEDIAN_S * FS / 2) + 1
K_MED2 = 2 * round(ia.BUBBLE_S * FS / 2) + 1
K_MEAN = max(1, round(ia.SMOOTH_S * FS))

CHAINS = {
    "raw": [],
    "0.5 s mean": ["mean"],
    "0.1 s median + 0.5 s mean": ["med1", "mean"],
    "full chain": ["med1", "med2", "mean"],
    "full chain + 1.5 s detection mean": ["med1", "med2", "mean", "det"],
}


def run_chain(v, steps):
    v = list(v)
    for s in steps:
        if s == "med1":
            v = ia.median_filter(v, K_MED1)
        elif s == "med2":
            v = ia.median_filter(v, K_MED2)
        elif s == "mean":
            v = ia.moving_average(v, K_MEAN)
        elif s == "det":
            v = ia.moving_average(v, max(1, round(ia.DETECT_S * FS)))
    return np.array(v)


def absorbance(v, t, base_s=5.0):
    i0 = v[t - t[0] < base_s].mean()
    return np.log10(i0 / np.clip(v, 1e-6, None))


def spill(A, t, tb=12.0):
    """As in make_figures.ica_spill: quadratic drift fitted away from the bolus, then the
    largest residual within 4 s of it. On noise alone this is the false-reflux statistic."""
    out = (t < tb - 6) | (t > tb + 12)
    r = A - np.polyval(np.polyfit(t[out], A[out], 2), t)
    return r[(t >= tb - 4) & (t <= tb + 4)].max()


def robust_sd(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


# ---------- noise: residual about a slow trend, in absorbance ----------
resid = {}
for ch, v in ss.items():
    trend = np.polyval(np.polyfit(t_ss, v, 2), t_ss)
    resid[ch] = v / trend - 1.0          # relative voltage noise (used for the simulation)

print(f"sample rate {FS:.1f} Hz; windows: median {K_MED1}, median {K_MED2}, mean {K_MEAN} samples")
print("\nNOISE MODEL (steady-state run)")
for ch, v in ss.items():
    r = resid[ch]
    A = -np.log10(1 + r)
    s = robust_sd(A)
    d = np.diff(v)
    s_white_V = robust_sd(d) / np.sqrt(2)
    bub = A < -5 * s
    runs = np.diff(np.r_[0, bub.astype(int), 0])
    n_ev = (runs == 1).sum()
    dur = (np.where(runs == -1)[0] - np.where(runs == 1)[0]) / FS if n_ev else np.array([0])
    k = ((A - A.mean()) ** 4).mean() / A.var() ** 2
    print(f"  {ch}: V0 {v.mean():.3f} V | Gaussian core sigma_A {s:.5f} (SD incl. tails {A.std():.5f}) | "
          f"white sigma_V {s_white_V * 1e3:.2f} mV = {s_white_V / 125e-6:.1f} LSB | kurtosis {k:.1f} | "
          f"bubble samples (A < -5 sigma) {bub.mean():.1%} in {n_ev} events, median {np.median(dur):.2f} s, "
          f"brighter side only: {(A > 5 * s).mean():.2%} on the dark side")

# white-noise floor across all trial baselines: sigma_V vs light level
pts = []
for f in sorted(glob.glob(str(ROOT / "injection_data" / "*aim-*_20261201-*[0-9].csv"))):
    t, ch = load(f)
    for name, v in ch.items():
        x = v[t < 5]
        if np.median(x) < ia.LOW_GAIN_V:
            continue
        pts.append((np.median(x), robust_sd(np.diff(x)) / np.sqrt(2)))
pts = np.array(pts)
print(f"  trial baselines (n = {len(pts)}, V0 {pts[:, 0].min():.2f}-{pts[:, 0].max():.2f} V): white sigma_V median "
      f"{np.median(pts[:, 1]) * 1e3:.2f} mV, IQR {np.percentile(pts[:, 1], 25) * 1e3:.2f}-"
      f"{np.percentile(pts[:, 1], 75) * 1e3:.2f} mV")

# ---------- figure 1: histograms + spectrum ----------
fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
for ax, ch, c in ((axs[0], "OA", C_OA), (axs[1], "ICA", C_ICA)):
    A = -np.log10(1 + resid[ch])
    s = robust_sd(A)
    lim = max(8 * s, np.percentile(np.abs(A), 99.9))
    bins = np.linspace(-lim, lim, 81)
    cnt, _, _ = ax.hist(A, bins=bins, color=c, alpha=0.75, label="Measured")
    xx = np.linspace(-lim, lim, 400)
    ax.plot(xx, len(A) * (bins[1] - bins[0]) * np.exp(-0.5 * (xx / s) ** 2) / (s * np.sqrt(2 * np.pi)),
            color="k", lw=1.4, label=f"Gaussian, σ = {s:.4f}")
    ax.set_yscale("log")
    ax.set_ylim(0.5, cnt.max() * 4)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    ax.set_xlabel("Absorbance noise")
    ax.set_ylabel("Samples")
    ax.set_title(f"({'a' if ch == 'OA' else 'b'}) {ch} cell", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=8.5)
ax = axs[2]
for ch, c in (("OA", C_OA), ("ICA", C_ICA)):
    A = -np.log10(1 + resid[ch])
    n = len(A)
    seg = 512
    win = np.hanning(seg)
    ps = []
    for i in range(0, n - seg + 1, seg // 2):
        x = (A[i:i + seg] - A[i:i + seg].mean()) * win
        ps.append(np.abs(np.fft.rfft(x)) ** 2 / (FS * (win ** 2).sum()) * 2)
    f = np.fft.rfftfreq(seg, 1 / FS)
    ax.loglog(f[1:], np.mean(ps, 0)[1:], color=c, lw=1.3, label=ch)
ax.axvspan(f[1], 0.3, color="#2e7d32", alpha=0.10, label="Dye pulse band")
ax.axvline(1 / ia.SMOOTH_S, color=GREY, ls=":", lw=1.2, label="0.5 s mean, first zero")
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("PSD (A²/Hz)")
ax.set_title("(c)", loc="left", fontsize=11)
ax.legend(frameon=False, fontsize=8.5)
for a in axs:
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "optical_noise.png", dpi=160)

# ---------- filter performance on real baselines ----------
print("\nREAL TRIAL BASELINES (first 5 s, normal-gain cells): absorbance noise after each chain")
base_sd = {k: [] for k in CHAINS}
for f in sorted(glob.glob(str(ROOT / "injection_data" / "*aim-*_20261201-*[0-9].csv"))):
    t, ch = load(f)
    for name, v in ch.items():
        if np.median(v[t < 5]) < ia.LOW_GAIN_V:
            continue
        for k, steps in CHAINS.items():
            A = absorbance(run_chain(v, steps), t)
            base_sd[k].append(A[(t > 1) & (t < 5)].std())     # skip the first second (edge effects)
for k in CHAINS:
    print(f"  {k:34s} median SD {np.median(base_sd[k]):.5f}  ({np.median(base_sd['raw']) / np.median(base_sd[k]):.1f}x lower than raw)")

# ---------- simulated pulses with recorded noise ----------
T = np.arange(0, 30, 1 / FS)
V0 = 0.25                                       # typical OA baseline on the injection day


def pulse(tm, peak, t0=11.0, alpha=3.0):
    x = np.clip((T - t0) / tm, 0, None)
    return peak * x ** alpha * np.exp(alpha * (1 - x))


def fwhm(a):
    above = np.where(a > a.max() / 2)[0]
    return (above[-1] - above[0]) / FS


rng = np.random.default_rng(1)
N_SHIFT = 100
print("\nSIMULATED PULSES (FWHM ~6 s, typical of real OA pulses) with recorded noise added, "
      f"{N_SHIFT} noise segments each")
sim = {}
true = pulse(4.4, 0.05)
for noise_ch in ("OA", "ICA"):
    r = resid[noise_ch]
    shifts = rng.integers(0, len(r), N_SHIFT)
    out = {k: dict(pk=[], dt=[], rmse=[], fa=[]) for k in CHAINS}
    for s in shifts:
        nz = np.roll(r, s)[:len(T)]
        v_clean = V0 * 10 ** (-true) * (1 + nz)
        v_noise = V0 * (1 + nz)
        for k, steps in CHAINS.items():
            A = absorbance(run_chain(v_clean, steps), T)
            out[k]["pk"].append(A.max() - true.max())
            out[k]["dt"].append(T[A.argmax()] - T[true.argmax()])
            m = (T > 5) & (T < 28)
            out[k]["rmse"].append(np.sqrt(np.mean((A[m] - true[m]) ** 2)))
            out[k]["fa"].append(spill(absorbance(run_chain(v_noise, steps), T), T))
    sim[noise_ch] = out
    print(f"  noise from the {noise_ch} cell (true peak A = {true.max():.3f}, FWHM {fwhm(true):.1f} s):")
    for k in CHAINS:
        o = {q: np.array(w) for q, w in out[k].items()}
        print(f"    {k:34s} peak error {o['pk'].mean():+.4f} ± {o['pk'].std():.4f} | peak time {o['dt'].mean():+.2f} ± "
              f"{o['dt'].std():.2f} s | RMSE {o['rmse'].mean():.4f} | noise-only spill median {np.median(o['fa']):.4f}, "
              f"95th pct {np.percentile(o['fa'], 95):.4f}, > reflux limit {LIMIT} in {(o['fa'] > LIMIT).mean():.0%}")

# peak retention against pulse width (clean, no noise): the cost of each filter
widths = np.linspace(0.12, 6.6, 50)
ret = {k: [] for k in CHAINS}
fw = []
for tm in widths:
    p = pulse(tm, 0.05)
    fw.append(fwhm(p))
    v = V0 * 10 ** (-p)
    for k, steps in CHAINS.items():
        ret[k].append(absorbance(run_chain(v, steps), T).max() / p.max())
fw = np.array(fw)
print("\nPEAK RETAINED (no noise) at FWHM 1, 2, 4, 6 s:")
for k in CHAINS:
    print(f"  {k:34s}", "  ".join(f"{np.interp(w, fw, ret[k]):.0%}" for w in (1, 2, 4, 6)))

# ---------- figure 2: example trace + peak retention ----------
fig, axs = plt.subplots(1, 2, figsize=(11, 3.9))
ax = axs[0]
nz = np.roll(resid["ICA"], 700)[:len(T)]
v = V0 * 10 ** (-true) * (1 + nz)
ax.plot(T, absorbance(v, T), color=GREY, lw=0.7, label="Raw")
ax.plot(T, absorbance(run_chain(v, CHAINS["full chain"]), T), color=C_ICA, lw=1.8, label="Filtered")
ax.plot(T, true, "k--", lw=1.1, label="True pulse")
ax.axhline(LIMIT, color=C_OA, ls=":", lw=1, label="Reflux limit")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Absorbance")
ax.set_title("(a)", loc="left", fontsize=11)
ax.legend(frameon=False, fontsize=8.5, loc="upper right")
ax = axs[1]
cols = {"raw": GREY, "0.1 s median + 0.5 s mean": C_OA, "full chain": C_ICA}
for k in cols:
    ax.plot(fw, np.array(ret[k]) * 100, color=cols[k], lw=1.8, label=k.capitalize())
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
fig.savefig(HERE / "optical_filter_performance.png", dpi=160)
print("\nwrote results/optical_noise.png, results/optical_filter_performance.png")
