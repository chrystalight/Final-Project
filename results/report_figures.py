"""Report figures in MATLAB-default style (results/matlab_style.py), plus the numbers quoted in the
report. All tests use recorded data only (no simulation).
    python results/report_figures.py
Writes results/fig_*.png."""
import csv
import glob
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))
import injection_analysis as ia  # noqa: E402
import matlab_style as ms  # noqa: E402

ms.use()
SESSION = ROOT / "calibration_data" / "dilution_series_20261130-133439"
STEADY = ROOT / "steady state trial" / "A1_inject_unknownmLdye_20261201-182453.csv"
DEMO = ROOT / "injection_data" / "A1_inject_0.5mLdye_aim-OA_20261201-211338.csv"
FS = 36.9


def rows_of(path):
    return list(csv.DictReader(open(path, newline="")))


def col(rows, k):
    return np.array([float(r[k]) if r[k] not in ("", "nan") else np.nan for r in rows])


def robust_sd(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def detrend_A(t, v, deg):
    """Absorbance about a polynomial trend, refitted without outliers (bubbles)."""
    keep = np.ones(len(v), bool)
    for _ in range(5):
        A = -np.log10(v / np.polyval(np.polyfit(t[keep], v[keep], deg), t))
        s = robust_sd(A[keep])
        keep = np.abs(A) < 3 * s
    return A


def gauss(ax, x, n, width, mu, s, **kw):
    ax.plot(x, n * width * np.exp(-0.5 * ((x - mu) / s) ** 2) / (s * np.sqrt(2 * np.pi)), **kw)


def save(fig, name):
    fig.savefig(HERE / name)
    plt.close(fig)
    print(f"wrote results/{name}")


# =============== OPTICAL NOISE ===============
static = {"OA": [], "ICA": []}
static_rec = {"OA": [], "ICA": []}
for r in csv.DictReader(open(SESSION / "opt101_calibration_summary.csv", newline="")):
    ch = {"A0": "ICA", "A1": "OA"}[r["channel"]]
    if ch == "ICA" and float(r["dye_fraction"]) == 0:
        continue                                   # the one static recording with outliers
    d = rows_of(SESSION / r["file"])
    t, v = col(d, "time_s"), col(d, "voltage_V")
    static[ch].append(detrend_A(t, v, 1))
    static_rec[ch].append((t, v))
static = {k: np.concatenate(v) for k, v in static.items()}
sr = rows_of(STEADY)
ts = col(sr, "time_s")
flowing = {"ICA": detrend_A(ts, col(sr, "ads_A0_V"), 2), "OA": detrend_A(ts, col(sr, "ads_A1_V"), 2)}

print("\nOPTICAL NOISE (absorbance)")
fig, axs = plt.subplots(2, 2, figsize=(9, 6.2))
for i, (name, src) in enumerate((("Static", static), ("Flowing", flowing))):
    for j, ch in enumerate(("OA", "ICA")):
        ax = axs[i, j]
        A = src[ch]
        s, m = robust_sd(A), np.median(A)
        lim = max(6 * s, np.percentile(np.abs(A - m), 99.9)) if name == "Flowing" else 5 * A.std()
        bins = np.linspace(m - lim, m + lim, 61)
        ms.hist(ax, A, bins)
        xx = np.linspace(bins[0], bins[-1], 400)
        gauss(ax, xx, len(A), bins[1] - bins[0], m, s, color=ms.ORANGE, lw=1.5)
        ax.set_title(f"{name}, {ch} cell")
        ax.set_xlabel("Absorbance")
        ax.set_ylabel("Count")
        ax.ticklabel_format(axis="x", style="sci", scilimits=(-2, 2))
        out = np.mean(np.abs(A - m) > 5 * s)
        print(f"  {name:8s} {ch:3s}: n {len(A):6d}, sd {A.std():.5f}, Gaussian-fit sd {s:.5f}, "
              f"outside 5 sd {out:.2%} (negative side {np.mean(A - m < -5 * s):.2%})")
axs[0, 0].legend(axs[0, 0].patches[:1] + axs[0, 0].lines[:1], ["Measured", "Gaussian fit"], loc="upper right")
fig.tight_layout()
save(fig, "fig_optical_noise_hist.png")

# static spectrum
fig, ax = plt.subplots(figsize=(5.5, 3.8))
for ch, c in (("OA", ms.BLUE), ("ICA", ms.ORANGE)):
    ps = []
    for t, v in static_rec[ch]:
        fs = (len(t) - 1) / (t[-1] - t[0])
        A = -np.log10(v / np.polyval(np.polyfit(t, v, 1), t))
        seg, win = 512, np.hanning(512)
        for k in range(0, len(A) - seg + 1, seg // 2):
            y = (A[k:k + seg] - A[k:k + seg].mean()) * win
            ps.append(np.abs(np.fft.rfft(y)) ** 2 / (fs * (win ** 2).sum()) * 2)
    f = np.fft.rfftfreq(512, 1 / fs)
    ax.loglog(f[1:], np.mean(ps, 0)[1:], color=c, label=f"{ch} cell")
    P = np.mean(ps, 0)
    tot = P[1:].sum()
    print(f"  static spectrum {ch}: fs {fs:.0f} Hz, <0.5 Hz {P[(f > 0) & (f < 0.5)].sum() / tot:.0%}, "
          f"17-19.5 + 23-26 Hz {(P[(f > 17) & (f < 19.5)].sum() + P[(f > 23) & (f < 26)].sum()) / tot:.0%}")
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("Power spectral density (A$^2$/Hz)")
ax.legend(loc="upper right")
save(fig, "fig_optical_psd.png")

# =============== OPTICAL FILTERING ON A REAL TRIAL ===============
K1 = 2 * round(ia.MEDIAN_S * FS / 2) + 1
K2 = 2 * round(ia.BUBBLE_S * FS / 2) + 1
KM = max(1, round(ia.SMOOTH_S * FS))
STAGES = [("Raw", []), ("0.1 s median", ["m1"]), ("+ 2 s median", ["m1", "m2"]), ("+ 0.5 s mean", ["m1", "m2", "mean"])]


def chain(v, steps):
    v = list(v)
    for s in steps:
        v = ia.median_filter(v, {"m1": K1, "m2": K2}[s]) if s != "mean" else ia.moving_average(v, KM)
    return np.array(v)


def to_A(t, v, base_s=5.0, i0=None):
    """Absorbance; i0 = the fully filtered baseline, shared by every stage so they line up."""
    i0 = v[t < base_s].mean() if i0 is None else i0
    return np.log10(i0 / np.clip(v, 1e-6, None))


def stages_A(t, v):
    out = {name: chain(v, st) for name, st in STAGES}
    i0 = out["+ 0.5 s mean"][t < 5].mean()
    return {name: to_A(t, x, i0=i0) for name, x in out.items()}


def base_sd(t, A):
    m = (t > 0.5) & (t < 5)
    return np.std(A[m] - np.polyval(np.polyfit(t[m], A[m], 1), t[m]))


dr = rows_of(DEMO)
td, vd = col(dr, "time_s"), col(dr, "ads_A1_V")
print(f"\nOPTICAL FILTERING, real trial {DEMO.name} (OA cell, V0 {vd[td < 5].mean():.3f} V)")
As = stages_A(td, vd)
ref_peak = As["0.1 s median"].max()
for name, A in As.items():
    i = A.argmax()
    print(f"  {name:14s} baseline sd {base_sd(td, A):.5f} | peak {A.max():.4f} at {td[i]:.2f} s | "
          f"peak / baseline sd {A.max() / base_sd(td, A):6.0f}")
fig, axs = plt.subplots(2, 1, figsize=(8, 6.2))
ax = axs[0]
ax.plot(td, As["Raw"], color="#9a9a9a", lw=0.6, label="Raw")
ax.plot(td, As["+ 0.5 s mean"], color=ms.BLUE, lw=1.6, label="Filtered")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Absorbance")
ax.legend(loc="upper right")
ax.set_title("(a)", loc="left")
ax = axs[1]
z = (td > 30) & (td < 50) if td[-1] > 50 else (td > 0) & (td < 20)
for (name, _), c in zip(STAGES, ("#9a9a9a", ms.YELLOW, ms.ORANGE, ms.BLUE)):
    ax.plot(td[z], As[name][z], color=c, lw=0.7 if name == "Raw" else 1.4, label=name)
ax.set_xlabel("Time (s)")
ax.set_ylabel("Absorbance")
ax.legend(loc="lower right", ncol=2)
ax.set_title("(b)", loc="left")
fig.tight_layout()
save(fig, "fig_optical_filter_trial.png")

# all 22 trials, normal-gain cells
print("\nOPTICAL FILTERING, all 1 Dec trials, normal-gain cells (median over cells)")
stats = {name: dict(sd=[], snr=[]) for name, _ in STAGES}
loss, shift = [], []
for f in sorted(glob.glob(str(ROOT / "injection_data" / "*aim-*_20261201-*[0-9].csv"))):
    r = rows_of(f)
    t = col(r, "time_s")
    for c in ("ads_A1_V", "ads_A0_V"):
        v = col(r, c)
        if v[t < 5].mean() < ia.LOW_GAIN_V:
            continue
        A = stages_A(t, v)
        for name in A:
            stats[name]["sd"].append(base_sd(t, A[name]))
        pk = A["0.1 s median"].max()
        if pk > 0.03:                                 # a real pulse in this cell
            loss.append(1 - A["+ 0.5 s mean"].max() / pk)
            shift.append(t[A["+ 0.5 s mean"].argmax()] - t[A["0.1 s median"].argmax()])
            for name in A:
                stats[name]["snr"].append(A[name].max() / base_sd(t, A[name]))
n_cells = len(stats["Raw"]["sd"])
sd0 = np.median(stats["Raw"]["sd"])
for name, _ in STAGES:
    s = np.median(stats[name]["sd"])
    print(f"  {name:14s} baseline sd {s:.5f} ({sd0 / s:4.1f}x lower) | peak / sd (cells with a pulse) "
          f"{np.median(stats[name]['snr']):6.0f}")
print(f"  {n_cells} cells; {len(loss)} with a pulse: peak lost to 2 s median + 0.5 s mean median {np.median(loss):.1%} "
      f"(range {min(loss):.1%} to {max(loss):.1%}), peak time shift median {np.median(shift):+.2f} s")

# =============== PRESSURE ===============
fc = ia.load_flow_calibration(ia.default_flow_calibration_paths())
pv = col(sr, "ads_A2_V")
q_raw = fc.slope * (pv - np.median(pv))
q_f = fc.slope * (np.array(ia.moving_average(list(pv), round(ia.FLOW_SMOOTH_S * FS))) - np.median(pv))
qr = q_raw - np.polyval(np.polyfit(ts, q_raw, 1), ts)
qf = q_f - np.polyval(np.polyfit(ts, q_f, 1), ts)
qf = qf[(ts > 1) & (ts < ts[-1] - 1)]
print(f"\nPRESSURE (OA sensor, steady run): raw sd {qr.std():.1f} mL/min, after 1 s mean {qf.std():.2f} mL/min "
      f"({qr.std() / qf.std():.0f}x lower); raw sd {np.std(pv) * 1e3:.1f} mV")
fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
for ax, q, title in ((axs[0], qr, "Raw"), (axs[1], qf, "After 1 s mean")):
    bins = np.linspace(q.mean() - 4 * q.std(), q.mean() + 4 * q.std(), 41)
    ms.hist(ax, q, bins)
    gauss(ax, np.linspace(bins[0], bins[-1], 300), len(q), bins[1] - bins[0], q.mean(), q.std(),
          color=ms.ORANGE, lw=1.5)
    ax.set_title(title)
    ax.set_xlabel("Flow noise (mL/min)")
    ax.set_ylabel("Count")
ax = axs[2]
y = (pv - pv.mean()) * np.hanning(len(pv))
P = np.abs(np.fft.rfft(y)) ** 2
f = np.fft.rfftfreq(len(pv), 1 / FS)
ax.semilogy(f[1:], P[1:], color=ms.BLUE, lw=0.8)
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("Power (a.u.)")
ax.set_title("Raw spectrum")
fig.tight_layout()
save(fig, "fig_pressure_noise.png")
print(f"  strongest lines (Hz, at 37 Hz sampling): {np.round(np.sort(f[1:][np.argsort(P[1:])[-4:]]), 2)}")

# real trial: flow raw vs 1 s mean
pd = col(dr, "ads_A2_V")
zero = ia.read_trace_zero(str(DEMO)) or fc.v0
fig, ax = plt.subplots(figsize=(8, 3.4))
ax.plot(td, fc.flow(pd, zero) if False else fc.slope * (pd - zero), color="#9a9a9a", lw=0.6, label="Raw")
ax.plot(td, fc.slope * (np.array(ia.moving_average(list(pd), round(FS))) - zero), color=ms.BLUE, lw=1.6,
        label="1 s mean")
ax.set_xlabel("Time (s)")
ax.set_ylabel("OA flow (mL/min)")
ax.legend(loc="upper right")
save(fig, "fig_pressure_filter_trial.png")

# Figs. 14 + 15 combined: noise (a, b), spectrum (c) on top, injection trace (d) underneath
fig = plt.figure(figsize=(12, 6.2))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.8])
top = [fig.add_subplot(gs[0, i]) for i in range(3)]
for ax, q, title in ((top[0], qr, "(a) Raw"), (top[1], qf, "(b) After 1 s mean")):
    bins = np.linspace(q.mean() - 4 * q.std(), q.mean() + 4 * q.std(), 41)
    ms.hist(ax, q, bins)
    gauss(ax, np.linspace(bins[0], bins[-1], 300), len(q), bins[1] - bins[0], q.mean(), q.std(),
          color=ms.ORANGE, lw=1.5)
    ax.set_title(title)
    ax.set_xlabel("Flow noise (mL/min)")
    ax.set_ylabel("Count")
top[2].semilogy(f[1:], P[1:], color=ms.BLUE, lw=0.8)
top[2].set_xlabel("Frequency (Hz)")
top[2].set_ylabel("Power (a.u.)")
top[2].set_title("(c) Raw spectrum")
ax = fig.add_subplot(gs[1, :])
ax.plot(td, fc.slope * (pd - zero), color="#9a9a9a", lw=0.6, label="Raw")
ax.plot(td, fc.slope * (np.array(ia.moving_average(list(pd), round(FS))) - zero), color=ms.BLUE, lw=1.6,
        label="1 s mean")
ax.set_xlabel("Time (s)")
ax.set_ylabel("OA flow (mL/min)")
ax.set_title("(d) OA flow during an injection")
ax.legend(loc="upper right")
fig.tight_layout()
save(fig, "fig_pressure_combined.png")

# =============== TEMPERATURE ===============
fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
ax = axs[0]
raw, ref = np.array([0.60, 99.10]), np.array([0.00, 99.67])
ax.plot(raw, ref, "o", color=ms.BLUE, mfc=ms.BLUE, label="Measured")
xx = np.linspace(-5, 105, 10)
ax.plot(xx, 1.012 * (xx - 0.60), color=ms.ORANGE, label="T = 1.012 (T$_{raw}$ − 0.60)")
ax.plot(xx, xx, "k:", lw=0.8, label="1:1")
ax.set_xlabel("DS18B20 reading (°C)")
ax.set_ylabel("Reference temperature (°C)")
ax.legend(loc="upper left")
ax.set_title("(a)", loc="left")
temp_runs = [ROOT / "injection_data" / f"A1_inject_1mLdye_aim-Both_20261202-{x}.csv" for x in ("122620", "123742")]
T_all, t_all, off = [], [], 0
for p in temp_runs:
    r = rows_of(p)
    t, T = col(r, "time_s"), col(r, "tank_temp_C")
    ok = T > -100
    t_all.append(t[ok] + off)
    T_all.append(T[ok])
    off += t[-1] + 2
t_all, T_all = np.concatenate(t_all), np.concatenate(T_all)
ax = axs[1]
ax.plot(t_all / 60, T_all, color=ms.BLUE)
ax.set_xlabel("Time (min)")
ax.set_ylabel("Tank temperature (°C)")
ax.set_title("(b)", loc="left")
ax = axs[2]
steps = np.diff(T_all)
steps = steps[steps != 0]
res = T_all - np.polyval(np.polyfit(t_all, T_all, 2), t_all)
ms.hist(ax, res, np.arange(-0.25, 0.25001, 0.0625 / 2))
ax.set_xlabel("Residual about trend (°C)")
ax.set_ylabel("Count")
ax.set_title("(c)", loc="left")
fig.tight_layout()
save(fig, "fig_temperature.png")
print(f"\nTEMPERATURE: {T_all[0]:.2f} -> {T_all[-1]:.2f} C over {t_all[-1] / 60:.1f} min; residual sd {res.std():.3f} C; "
      f"smallest step {np.min(np.abs(steps)):.4f} C; distinct readings {len(np.unique(T_all))}")

# =============== OPTICAL CALIBRATION (all points, no fit) ===============
cal = {"OA": [], "ICA": []}
for r in csv.DictReader(open(SESSION / "opt101_calibration_summary.csv", newline="")):
    ch = {"A0": "ICA", "A1": "OA"}[r["channel"]]
    cal[ch].append((100 * float(r["dye_fraction"]), float(r["mean_V"]), float(r["std_V"])))
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
print("\nOPTICAL CALIBRATION")
for ch, c, mk in (("OA", ms.BLUE, "o"), ("ICA", ms.ORANGE, "s")):
    x, V, sV = (np.array(v) for v in zip(*sorted(cal[ch])))
    A = np.log10(V[0] / V)
    sA = sV / (V * np.log(10))
    axs[0].errorbar(x, A, yerr=2 * sA, fmt=mk, color=c, mfc=c, ms=5, capsize=3, label=f"{ch} cell")
    axs[1].errorbar(x, V, yerr=2 * sV, fmt=mk, color=c, mfc=c, ms=5, capsize=3, label=f"{ch} cell")
    k = 6
    p = np.polyfit(x[:k], A[:k], 1)
    r2 = 1 - np.sum((A[:k] - np.polyval(p, x[:k])) ** 2) / np.sum((A[:k] - A[:k].mean()) ** 2)
    print(f"  {ch}: levels {np.round(x, 1)} %; A {np.round(A, 4)}; within-fill sd_A {sA.min():.4f}-{sA.max():.4f}; "
          f"first-step slope {A[1] / x[1]:.4f} per %, LOD (3 sd blank / slope) {3 * sA[0] / (A[1] / x[1]):.2f} %; "
          f"lowest-6 line A = {p[0]:.5f} x + {p[1]:.4f}, R2 {r2:.2f}")
axs[0].set_xlabel("Dye concentration (% v/v)")
axs[0].set_ylabel("Absorbance, log$_{10}$(V$_0$/V)")
axs[0].legend(loc="lower right")
axs[0].set_title("(a)", loc="left")
axs[1].set_xlabel("Dye concentration (% v/v)")
axs[1].set_ylabel("Photodiode output (V)")
axs[1].legend(loc="upper right")
axs[1].set_title("(b)", loc="left")
fig.tight_layout()
save(fig, "fig_optical_calibration.png")
