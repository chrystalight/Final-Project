"""Can the sensors tell when the loop is primed? Two back-to-back 300 s recordings (2 Dec,
11:49:32-11:54:32 and 11:54:37-11:59:37) of the loop being primed, with the events narrated
live (times below, run time in s). Plots every signal on one 600 s axis with the events marked,
and prints per-phase statistics. Writes results/priming_analysis.png.
    python results/priming_analysis.py"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "injection_data"
RUNS = ["A1_inject_1mLdye_aim-Both_20261202-115432.csv", "A1_inject_1mLdye_aim-Both_20261202-115937.csv"]
GAP = 5.0          # s between the end of run 1 and the start of run 2
SLOPE = 479.0      # mL/min per V (flow calibration, same sensor model on both branches)
K_HALL = 0.764     # Hall pulses/s per mL/min

# (run, t_s, label) as narrated
EVENTS = [
    (1, 88, "not primed"), (1, 100, "femoral clamped"), (1, 190, "ICA + femoral released"),
    (1, 208, "upper outlets not primed"), (1, 216, "topping up tank"), (1, 238, "tank topped up"),
    (1, 246, "femoral + ICA clamped"), (1, 270, "femoral + ICA released"),
    (2, 0, "run 2: pump off/on cycles"), (2, 30, "pump off"), (2, 35, "pump on"),
    (2, 70, "femoral + ICA clamped"), (2, 85, "femoral released"), (2, 96, "pump off"),
    (2, 105, "pump on (pulse)"), (2, 115, "femoral clamped"), (2, 155, "bubbles in ICA"),
    (2, 175, "pump off"), (2, 205, "pump on (steady)"), (2, 218, "squeezing lines"),
    (2, 260, "looks primed"), (2, 290, "pump off"),
]


def load(name):
    with open(DATA / name, newline="") as f:
        rows = list(csv.DictReader(f))
    col = lambda k: np.array([float(r[k]) if r[k] else np.nan for r in rows])
    return {k: col(k) for k in ("time_s", "ads_A0_V", "ads_A1_V", "ads_A2_V", "ads_A3_V", "hall_pulses", "tank_temp_C")}


def windows(t, y, w=1.0):
    """Per w-second window: centre time, mean, sd (the pump ripple), max-min."""
    edges = np.arange(t[0], t[-1], w)
    idx = np.searchsorted(t, edges)
    out = []
    for a, b in zip(idx[:-1], idx[1:]):
        seg = y[a:b]
        if len(seg) > 5:
            out.append((t[a:b].mean(), seg.mean(), seg.std(), np.ptp(seg)))
    return np.array(out).T


def hall_rate(t, n, w=1.0):
    edges = np.arange(t[0], t[-1], w)
    c = np.interp(edges, t, n)
    return edges[:-1] + w / 2, np.diff(c) / w


runs = [load(r) for r in RUNS]
off = [0.0, runs[0]["time_s"][-1] + GAP]
T = lambda run, t: off[run - 1] + t

fig, axs = plt.subplots(6, 1, figsize=(15, 15), sharex=True)
for i, d in enumerate(runs):
    t = d["time_s"] + off[i]
    for ax, ch, name, colr in ((axs[0], "ads_A2_V", "OA", "#0b1f4b"), (axs[0], "ads_A3_V", "ICA", "#d10f58")):
        tc, m, s, _ = windows(t, d[ch])
        ax.plot(tc, m, color=colr, lw=1.2, label=f"{name} pressure, 1 s mean" if i == 0 else None)
        axs[1].plot(tc, s * 1000, color=colr, lw=1.0, label=f"{name} ripple (1 s sd)" if i == 0 else None)
    th, hr = hall_rate(t, d["hall_pulses"])
    axs[2].plot(th, hr / K_HALL, color="#2a7f62", lw=1.0)
    axs[3].plot(t, d["ads_A1_V"], color="#0b1f4b", lw=0.6, label="OA cell (A1)" if i == 0 else None)
    axs[4].plot(t, d["ads_A0_V"], color="#d10f58", lw=0.6, label="ICA cell (A0)" if i == 0 else None)
    axs[5].plot(t, d["tank_temp_C"], color="#c0662b", lw=1.2)

axs[0].set_ylabel("pressure sensor (V)")
axs[1].set_ylabel("pump ripple, sd (mV)")
axs[2].set_ylabel("inlet Hall flow\n(mL/min)")
axs[3].set_ylabel("OA cell (V)")
axs[4].set_ylabel("ICA cell (V)")
axs[5].set_ylabel("tank temp (°C)")
for ax in axs[[0, 1, 3, 4]]:
    ax.legend(loc="upper left", fontsize=8, frameon=False)
for run, t0, lab in EVENTS:
    x = T(run, t0)
    for ax in axs:
        ax.axvline(x, color="0.75", lw=0.7, ls="--", zorder=0)
    axs[0].text(x, 1.0, " " + lab, transform=axs[0].get_xaxis_transform(), rotation=60, fontsize=7,
                va="bottom", ha="left", color="0.3")
axs[0].axvspan(off[1] - GAP, off[1], color="0.9")
axs[-1].set_xlabel("time since start of run 1 (s); run 2 starts at %.0f s" % off[1])
for ax in axs:
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(HERE / "priming_analysis.png", dpi=130)

# per-phase numbers
def phase(run, a, b, label):
    d = runs[run - 1]
    t = d["time_s"]
    m = (t >= a) & (t < b)
    th, hr = hall_rate(t, d["hall_pulses"])
    mh = (th >= a) & (th < b)
    r2 = windows(t[m], d["ads_A2_V"][m])[2].mean() * 1000
    r3 = windows(t[m], d["ads_A3_V"][m])[2].mean() * 1000
    print(f"{label:34s} OA P {d['ads_A2_V'][m].mean():.3f} V (ripple {r2:4.1f} mV)  "
          f"ICA P {d['ads_A3_V'][m].mean():.3f} V (ripple {r3:4.1f} mV)  Hall {np.median(hr[mh]) / K_HALL:6.1f} mL/min  "
          f"OA cell {d['ads_A1_V'][m].mean():.3f}±{d['ads_A1_V'][m].std():.3f}  ICA cell {d['ads_A0_V'][m].mean():.3f}±{d['ads_A0_V'][m].std():.3f}")

phase(1, 0, 88, "run1 0-88 (not primed)")
phase(1, 100, 190, "run1 100-190 (clamping)")
phase(1, 270, 300, "run1 270-300 (not primed)")
phase(2, 40, 70, "run2 40-70 (bubbles)")
phase(2, 230, 258, "run2 230-258 (nearly primed)")
phase(2, 262, 288, "run2 262-288 (primed, pump on)")
phase(2, 292, 300, "run2 292-300 (primed, pump off)")
print("wrote results/priming_analysis.png")
