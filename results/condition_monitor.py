"""Can the system tell that trial conditions changed? The warm-water trial (2 Dec, ending 12:59:14):
the first 60 s are taken as the reference conditions (as if the expert had just set the standard);
afterwards each signal is checked against a tolerance band around that reference, offline, the way
a live monitor would. Writes results/condition_monitor.png.
    python results/condition_monitor.py"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
FILE = HERE.parent / "injection_data" / "A1_inject_5mLdye_aim-Both_20261202-125914.csv"
K_HALL = 0.764           # Hall pulses/s per mL/min
REF_S = 60.0             # reference window: the conditions the standard was set under
WIN = 5.0                # s per point
TOL_T = 1.0              # deg C  (about 2.3% viscosity)
TOL_Q = 0.05             # 5% of reference inlet flow

rows = list(csv.DictReader(open(FILE, newline="")))
col = lambda k: np.array([float(r[k]) if r[k] else np.nan for r in rows])
t, T, hp = col("time_s"), col("tank_temp_C"), col("hall_pulses")

pts = []
for a in np.arange(t[0], t[-1] - WIN, WIN):
    m = (t >= a) & (t < a + WIN)
    q = (np.interp(a + WIN, t, hp) - np.interp(a, t, hp)) / WIN / K_HALL
    pts.append((a + WIN, np.nanmedian(T[m]), q))
tm, Tw, Q = np.array(pts).T
ref = tm <= REF_S
T0, Q0 = np.nanmedian(Tw[ref]), np.median(Q[ref])
flag_T = np.abs(Tw - T0) > TOL_T
flag_Q = np.abs(Q - Q0) > TOL_Q * Q0
flag = flag_T | flag_Q
first = lambda f: tm[np.argmax(f)] if f.any() else None
print(f"reference (first {REF_S:.0f} s): {T0:.2f} C, {Q0:.1f} mL/min")
print(f"temperature flag first at {first(flag_T)} s; flow flag first at {first(flag_Q)} s; any flag at {first(flag)} s")
i_jump = np.argmax(np.diff(Tw) > 0.3)
print(f"warm water reached the probe at about {tm[i_jump]:.0f} s")

fig, axs = plt.subplots(2, 1, figsize=(10, 5.6), sharex=True)
for ax, y, y0, tol, f, lab, c in ((axs[0], Tw, T0, TOL_T, flag_T, "tank temperature (°C)", "#c0662b"),
                                  (axs[1], Q, Q0, TOL_Q * Q0, flag_Q, "inlet flow (mL/min)", "#2a7f62")):
    ax.axvspan(0, REF_S, color="#dfe8f5", zorder=0)
    ax.fill_between([0, tm[-1]], y0 - tol, y0 + tol, color="0.9", zorder=0)
    ax.axhline(y0, color="0.5", lw=0.8, ls="--")
    ax.plot(tm, y, color=c, lw=2)
    ax.plot(tm[f], y[f], "o", color="#b03a2e", ms=4)
    ax.set_ylabel(lab)
    ax.spines[["top", "right"]].set_visible(False)
axs[0].text(REF_S / 2, axs[0].get_ylim()[1], "expert sets\nthe standard", ha="center", va="top", fontsize=9, color="#2a4d80")
axs[0].text(tm[-1], T0 + TOL_T, f"  ±{TOL_T:g} °C", va="center", fontsize=9, color="0.4")
axs[1].text(tm[-1], Q0 + TOL_Q * Q0, f"  ±{TOL_Q * 100:g}%", va="center", fontsize=9, color="0.4")
tf = first(flag)
for ax in axs:
    ax.axvline(tf, color="#b03a2e", lw=1.2)
axs[0].annotate(f"FLAG at {tf:.0f} s:\nconditions changed", xy=(tf, T0 + TOL_T), xytext=(tf - 150, T0 + 3.5),
                fontsize=10, color="#b03a2e", fontweight="bold", arrowprops=dict(arrowstyle="->", color="#b03a2e"))
axs[1].set_xlabel("time (s)  ·  warm water poured into the tank partway through")
fig.suptitle("The system notices when conditions drift from the expert's", x=0.01, ha="left",
             fontsize=13, fontweight="bold")
fig.tight_layout()
fig.savefig(HERE / "condition_monitor.png", dpi=160)
print("wrote results/condition_monitor.png")
