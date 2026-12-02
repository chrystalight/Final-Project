"""Figures for the demo-stage slides.
  ready_check.png  stage 1: priming run 1 (2 Dec 11:49): pump on, branch priming (pressure ripple),
                   OA cell air vs liquid, with the demo GUI's thresholds
  benchmark.png    stage 2: the 22:36 OA-aimed injection (1 Dec) used as the expert's: OA and ICA
                   absorbance, with its ICA reflux marked as the limit
    python results/demo_stage_figures.py"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import injection_analysis as ia  # noqa: E402

DATA = HERE.parent / "injection_data"
K_HALL = 0.764
PUMP_ON, RIPPLE, DARK = 20, 0.040, 0.09     # the demo GUI's thresholds

# ---------- stage 1: ready check ----------
rows = list(csv.DictReader(open(DATA / "A1_inject_1mLdye_aim-Both_20261202-115432.csv", newline="")))
col = lambda k: np.array([float(r[k]) for r in rows])
t, hp, a1, a2, a3 = col("time_s"), col("hall_pulses"), col("ads_A1_V"), col("ads_A2_V"), col("ads_A3_V")
T_END = 235
edges = np.arange(0, T_END, 1.0)
tc = edges + 0.5
hall = np.array([(np.interp(a + 1, t, hp) - np.interp(a, t, hp)) / K_HALL for a in edges])
rip = {k: np.array([v[(t >= a) & (t < a + 1)].std() for a in edges]) * 1000 for k, v in (("OA", a2), ("ICA", a3))}
cell = np.array([np.median(a1[(t >= a) & (t < a + 1)]) for a in edges])

fig, axs = plt.subplots(3, 1, figsize=(10, 6.6), sharex=True)
axs[0].plot(tc, hall, color="#2a7f62", lw=2)
axs[0].axhline(PUMP_ON, color="0.5", ls="--", lw=1)
axs[0].set_ylabel("inlet flow,\nHall (mL/min)")
axs[1].plot(tc, rip["OA"], color="#1f8a9a", lw=1.8, label="OA")
axs[1].plot(tc, rip["ICA"], color="#7a3db8", lw=1.8, label="ICA")
axs[1].axhline(RIPPLE * 1000, color="0.5", ls="--", lw=1)
axs[1].set_ylabel("pump ripple on\npressure sensor (mV)")
axs[1].legend(frameon=False, fontsize=9, loc="upper left")
axs[2].plot(tc, cell, color="#1f8a9a", lw=1.8)
axs[2].axhline(DARK, color="0.5", ls="--", lw=1)
axs[2].set_ylabel("OA cell (V)")
axs[2].set_xlabel("time (s)")
for ax in axs:
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "ready_check.png", dpi=160)
print("wrote results/ready_check.png")

# ---------- stage 2: the expert's benchmark injection ----------
f = DATA / "A1_inject_0.25mLdye_aim-OA_20261201-223640.csv"
inp = ia.read_trace_inputs(f)
tt = ia.read_trace(f)[0]
cp = ia.default_calibration_paths()
res = {k: ia.analyze(tt, inp[c], ia.load_calibration(cp, ch), 0.25, None, 0.05, 5)
       for k, c, ch in (("OA", "ads_A1_V", "A1"), ("ICA", "ads_A0_V", "A0"))}
oa, ica = np.array(res["OA"]["A"]), np.array(res["ICA"]["A"])
tt = np.array(tt)
i_peak = int(np.argmax(oa))
tb = tt[i_peak]
# remove the ICA cell's slow drift: quadratic fitted away from the bolus (as in make_figures.ica_spill)
out = (tt < tb - 6) | (tt > tb + 12)
ica = ica - np.polyval(np.polyfit(tt[out] / 60, ica[out], 2), tt / 60)
w = (tt > tb - 4) & (tt < tb + 4)
reflux = ica[w].max()
print(f"expert OA peak {oa.max():.3f} A at {tt[i_peak]:.1f} s; ICA reflux {reflux:.4f} A")

fig, axs = plt.subplots(2, 1, figsize=(10, 5.6), sharex=True)
axs[0].plot(tt, oa, color="#1f8a9a", lw=2)
axs[0].set_ylabel("OA absorbance")
axs[1].plot(tt, ica, color="#7a3db8", lw=2)
axs[1].axhline(reflux, color="#1e7b3a", ls=":", lw=2)
axs[1].set_ylabel("ICA absorbance (drift removed)")
axs[1].set_xlabel("time (s)")
axs[1].set_xlim(0, 30)
for ax in axs:
    ax.axvspan(0, 5, color="#dfe8f5", zorder=0)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "benchmark.png", dpi=160)
print("wrote results/benchmark.png")
