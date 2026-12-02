"""Long steady run for the tank thermometer (2 Dec): two consecutive ~600 s recordings with the
pump left running since the fast-sampling test (~12:06). Does the tank warm, and do the pressure
flows follow the water's viscosity (Hagen-Poiseuille: dP = R * mu(T) * Q) while the inlet Hall
flow stays put? Writes results/temperature_long_run.png.
    python results/temperature_long_run.py"""
import csv
from datetime import datetime, timedelta
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "injection_data"
RUNS = ["A1_inject_1mLdye_aim-Both_20261202-122620.csv", "A1_inject_1mLdye_aim-Both_20261202-123742.csv"]
K_HALL = 0.764      # Hall pulses/s per mL/min
V0 = 2.455          # both pressure sensors, pump off with lines full (end of the 11:59 priming run)
WIN = 10.0          # s per point


def mu_water(T_c):
    """Water viscosity (Pa s), Vogel equation."""
    return 2.414e-5 * 10 ** (247.8 / (T_c + 273.15 - 140.0))


def load(name):
    with open(DATA / name, newline="") as f:
        rows = list(csv.DictReader(f))
    col = lambda k: np.array([float(r[k]) if r[k] else np.nan for r in rows])
    d = {k: col(k) for k in ("time_s", "ads_A0_V", "ads_A1_V", "ads_A2_V", "ads_A3_V", "hall_pulses", "tank_temp_C")}
    end = datetime.strptime(name.rsplit("_", 1)[1][:15], "%Y%m%d-%H%M%S")
    d["clock0"] = end - timedelta(seconds=float(d["time_s"][-1]))
    return d


runs = [load(r) for r in RUNS]
t0 = runs[0]["clock0"]
pts = []
for d in runs:
    off = (d["clock0"] - t0).total_seconds()
    t = d["time_s"]
    for a in np.arange(t[0], t[-1] - WIN, WIN):
        m = (t >= a) & (t < a + WIN)
        if m.sum() < 100:
            continue
        hall = (np.interp(a + WIN, t, d["hall_pulses"]) - np.interp(a, t, d["hall_pulses"])) / WIN / K_HALL
        pts.append((off + a + WIN / 2, np.nanmedian(d["tank_temp_C"][m]), hall,
                    d["ads_A2_V"][m].mean() - V0, d["ads_A3_V"][m].mean() - V0,
                    d["ads_A1_V"][m].mean(), d["ads_A0_V"][m].mean()))
P = np.array(pts)
tm, T, hall, dpa, dpi, oa, ica = P.T
ok = np.isfinite(T) & (T > 0) & (hall > 20)
mu = mu_water(T)

print(f"recordings: {runs[0]['clock0']:%H:%M:%S} to {(runs[1]['clock0'] + timedelta(seconds=float(runs[1]['time_s'][-1]))):%H:%M:%S}")
print(f"tank temperature: {T[ok][0]:.2f} -> {T[ok][-1]:.2f} C (range {T[ok].min():.2f}-{T[ok].max():.2f})")
print(f"viscosity change over the run: {100 * (mu[ok][-1] / mu[ok][0] - 1):+.1f}%")
print(f"Hall flow: {hall[ok].mean():.1f} mL/min, first 5 min {hall[ok][:30].mean():.1f}, last 5 min {hall[ok][-30:].mean():.1f}")
for name, dp in (("OA dP", dpa), ("ICA dP", dpi)):
    first, last = dp[ok][:30].mean(), dp[ok][-30:].mean()
    pred = mu[ok][-30:].mean() / mu[ok][:30].mean() * hall[ok][-30:].mean() / hall[ok][:30].mean()
    r = np.corrcoef(T[ok], dp[ok])[0, 1]
    print(f"{name}: first 5 min {1000 * first:6.1f} mV, last 5 min {1000 * last:6.1f} mV ({100 * (last / first - 1):+.1f}%); "
          f"viscosity x Hall predicts {100 * (pred - 1):+.1f}%; corr with T {r:+.2f}")
print(f"OA cell: {oa[ok][:30].mean():.3f} -> {oa[ok][-30:].mean():.3f} V; ICA cell: {ica[ok][:30].mean():.3f} -> {ica[ok][-30:].mean():.3f} V")

fig, axs = plt.subplots(4, 1, figsize=(11, 10), sharex=True)
x = tm / 60
axs[0].plot(x, T, color="#c0662b", lw=1.5)
axs[0].set_ylabel("tank temp (°C)")
ax2 = axs[0].twinx()
ax2.plot(x, 1000 * mu, color="0.5", lw=1, ls="--")
ax2.set_ylabel("water viscosity (mPa·s)", color="0.4")
axs[1].plot(x, hall, color="#2a7f62", lw=1.2)
axs[1].set_ylabel("inlet Hall flow\n(mL/min)")
for dp, c, lab in ((dpa, "#0b1f4b", "OA"), (dpi, "#d10f58", "ICA")):
    axs[2].plot(x, 1000 * dp, color=c, lw=1.2, label=f"{lab} pressure − pump-off zero")
    pred = dp[ok][:30].mean() * (mu * hall) / (mu[ok][:30].mean() * hall[ok][:30].mean())
    axs[2].plot(x, 1000 * pred, color=c, lw=0.8, ls=":", label=f"{lab} predicted from μ(T) × Hall")
axs[2].set_ylabel("ΔV (mV)")
axs[2].legend(fontsize=8, frameon=False, ncol=2)
axs[3].plot(x, oa, color="#0b1f4b", lw=1, label="OA cell")
axs[3].plot(x, ica, color="#d10f58", lw=1, label="ICA cell")
axs[3].set_ylabel("optical (V)")
axs[3].legend(fontsize=8, frameon=False)
axs[3].set_xlabel(f"minutes since {t0:%H:%M:%S}")
for ax in axs:
    ax.spines[["top"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "temperature_long_run.png", dpi=130)
print("wrote results/temperature_long_run.png")
