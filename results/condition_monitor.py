"""Condition monitoring: does the system notice when trial conditions drift from the reference
(the conditions an expert set the standard under)? Four signals on one time axis:
  tank temperature, inlet Hall flow, and OA / ICA flow from the pressure sensors.
The pressure flows are temperature-corrected: dP = R*mu(T)*Q, so
  Q = slope*(V - V0) * mu(T_cal)/mu(T),  T_cal = 22.6 C (flow calibration water temperature).
Pressure filtering: 1 s means (removes pump ripple), then a running median and running mean whose
length scales with the recording (5 s for the clamp, 15 s for the warm water, 30 s for the long run).
The flag line marks the first moment two or more sensors are out of band at once (one noisy sensor
alone does not raise it).
A reference window plays the expert's conditions; afterwards each signal is checked against a band.

Three recordings (2 Dec):
  condition_monitor.png  warm water poured into the tank (12:59 trial)
  occlusion_monitor.png  femoral outlet clamped then released (priming run 1, 11:54)
  heating_monitor.png    21 min of steady running: the pump slowly heats the tank (12:16-12:37)
    python results/condition_monitor.py"""
import csv
import sys
from datetime import datetime, timedelta
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import injection_analysis as ia  # noqa: E402

DATA = HERE.parent / "injection_data"
K_HALL = 0.764          # Hall pulses/s per mL/min
V0 = 2.455              # pump-off zero, both pressure sensors (end of the 11:59 run, lines full)
SLOPE = ia.load_flow_calibration(ia.default_flow_calibration_paths()).slope   # mL/min per V
T_CAL = ia.FLOW_CAL_TEMP_C
TOL_T, TOL_HALL, TOL_P = 1.0, 0.05, 0.10   # deg C; fraction of reference flow; fraction (or 3 sd)


def mu(T):
    """Water viscosity, Pa s (Vogel equation)."""
    return 2.414e-5 * 10 ** (247.8 / (T + 273.15 - 140.0))


def run_med(y, k):
    h = k // 2
    return np.array([np.nanmedian(y[max(0, i - h):i + h + 1]) for i in range(len(y))])


def run_mean(y, k):
    h = k // 2
    return np.array([np.nanmean(y[max(0, i - h):i + h + 1]) for i in range(len(y))])


def load(names, win):
    """1 s bins over one or more consecutive recordings, on one clock (gaps left empty)."""
    out = {k: [] for k in ("t", "T", "hall", "oa", "ica")}
    t_first = None
    for name in names:
        rows = list(csv.DictReader(open(DATA / name, newline="")))
        col = lambda k: np.array([float(r[k]) if r[k] else np.nan for r in rows])
        t, T, hp, a2, a3 = col("time_s"), col("tank_temp_C"), col("hall_pulses"), col("ads_A2_V"), col("ads_A3_V")
        end = datetime.strptime(name.rsplit("_", 1)[1][:15], "%Y%m%d-%H%M%S")
        start = end - timedelta(seconds=float(t[-1]))
        t_first = t_first or start
        off = (start - t_first).total_seconds()
        if out["t"]:
            for k in out:
                out[k].append(np.nan)      # break the line across the gap
        for a in np.arange(0, t[-1] - 1, 1.0):
            m = (t >= a) & (t < a + 1)
            Tm = np.nanmedian(T[m]) if np.any(np.isfinite(T[m])) else np.nan
            out["t"].append(off + a + 0.5)
            out["T"].append(Tm if Tm > 0 else np.nan)
            out["hall"].append((np.interp(a + 1, t, hp) - np.interp(a, t, hp)) / K_HALL)
            out["oa"].append(a2[m].mean())
            out["ica"].append(a3[m].mean())
    d = {k: np.array(v, dtype=float) for k, v in out.items()}
    d["T"] = run_med(d["T"], 5)
    corr = mu(T_CAL) / mu(np.where(np.isfinite(d["T"]), d["T"], T_CAL))
    d["hall"] = run_mean(d["hall"], 5)
    for k in ("oa", "ica"):
        q = SLOPE * (d[k] - V0) * corr                 # temperature-corrected flow, mL/min
        d[k] = run_mean(run_med(q, win), win)
    return d, t_first


def figure(names, ref, out, win, t_end=None):
    d, t0 = load(names, win)
    keep = ~(d["t"] > t_end) if t_end else np.ones(len(d["t"]), bool)
    t = d["t"][keep]
    minutes = np.nanmax(t) > 900
    x = t / 60 if minutes else t
    refm = (t >= ref[0]) & (t <= ref[1])
    panels = (("T", "tank temp (°C)", "#c0662b", "abs", TOL_T),
              ("hall", "inlet flow,\nHall (mL/min)", "#2a7f62", "frac", TOL_HALL),
              ("oa", "OA flow,\npressure (mL/min)", "#1f8a9a", "frac", TOL_P),
              ("ica", "ICA flow,\npressure (mL/min)", "#7a3db8", "frac", TOL_P))
    fig, axs = plt.subplots(4, 1, figsize=(10, 8), sharex=True)
    firsts, flags = [], []
    print(f"\n{out}: start {t0:%H:%M:%S}, reference {ref[0]:.0f}-{ref[1]:.0f} s")
    for ax, (k, lab, c, kind, tol) in zip(axs, panels):
        y = d[k][keep]
        y0 = np.nanmedian(y[refm])
        band = tol if kind == "abs" else max(tol * abs(y0), 3 * np.nanstd(y[refm]))
        f = np.isfinite(y) & (np.abs(y - y0) > band) & (t > ref[1])
        ax.axvspan(*(np.array(ref) / (60 if minutes else 1)), color="#dfe8f5", zorder=0)
        ax.fill_between([np.nanmin(x), np.nanmax(x)], y0 - band, y0 + band, color="0.92", zorder=0)
        ax.axhline(y0, color="0.55", lw=0.8, ls="--")
        ax.plot(x, y, color=c, lw=2)
        ax.plot(x[f], y[f], "o", color="#b03a2e", ms=3.5)
        ax.set_ylabel(lab, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
        first = t[np.argmax(f)] if f.any() else None
        firsts.append(first)
        flags.append(f)
        print(f"  {k:5s} reference {y0:7.2f}, band +-{band:.2f}, first flag {first}")
    agree = np.sum(flags, axis=0) >= 2
    if agree.any():
        tf = t[np.argmax(agree)]
        print(f"  two or more sensors out of band first at {tf:.1f} s")
        for ax in axs:
            ax.axvline(tf / (60 if minutes else 1), color="#b03a2e", lw=1.2)
    axs[-1].set_xlabel("time (min)" if minutes else "time (s)")
    fig.tight_layout()
    fig.savefig(HERE / out, dpi=160)
    T = d["T"][keep]
    print(f"  temperature {np.nanmin(T):.2f} -> {np.nanmax(T):.2f} C over {np.nanmax(t) / 60:.1f} min")


figure(["A1_inject_5mLdye_aim-Both_20261202-125914.csv"], (0, 60), "condition_monitor.png", win=15)
figure(["A1_inject_1mLdye_aim-Both_20261202-115432.csv"], (20, 80), "occlusion_monitor.png", win=5, t_end=235)
figure(["A1_inject_1mLdye_aim-Both_20261202-122620.csv", "A1_inject_1mLdye_aim-Both_20261202-123742.csv"],
       (0, 120), "heating_monitor.png", win=31)
