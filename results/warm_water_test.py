"""Warm-water step (2 Dec, recording ending 12:59:14): warm water poured into the tank with the
pump running. Hagen-Poiseuille says dP = R * mu(T) * Q, so the pressure drop per unit of Hall
flow should fall with the water's viscosity. Writes results/warm_water_test.png.
    python results/warm_water_test.py"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
FILE = HERE.parent / "injection_data" / "A1_inject_5mLdye_aim-Both_20261202-125914.csv"
K_HALL = 0.764      # Hall pulses/s per mL/min
V0 = 2.455          # pump-off zero, both pressure sensors (11:59 priming run)
WIN = 5.0


def mu_water(T_c):
    return 2.414e-5 * 10 ** (247.8 / (T_c + 273.15 - 140.0))


with open(FILE, newline="") as f:
    rows = list(csv.DictReader(f))
col = lambda k: np.array([float(r[k]) if r[k] else np.nan for r in rows])
t, T, hp = col("time_s"), col("tank_temp_C"), col("hall_pulses")
a2, a3, a0, a1 = col("ads_A2_V"), col("ads_A3_V"), col("ads_A0_V"), col("ads_A1_V")

pts = []
for a in np.arange(t[0], t[-1] - WIN, WIN):
    m = (t >= a) & (t < a + WIN)
    q = (np.interp(a + WIN, t, hp) - np.interp(a, t, hp)) / WIN / K_HALL
    pts.append((a + WIN / 2, np.nanmedian(T[m]), q, a2[m].mean() - V0, a3[m].mean() - V0, a1[m].mean(), a0[m].mean()))
tm, Tw, Q, dpa, dpi, oa, ica = np.array(pts).T
ok = np.isfinite(Tw) & (Tw > 0) & (Q > 20)
mu = mu_water(Tw)

i_pour = np.argmax(np.diff(Tw) > 0.3) if np.any(np.diff(Tw) > 0.3) else None
print(f"{len(t)} samples, {t[-1]:.0f} s; temperature {np.nanmin(Tw):.2f} -> {np.nanmax(Tw):.2f} C, end {Tw[-1]:.2f}")
if i_pour is not None:
    print(f"temperature jumps at about {tm[i_pour]:.0f} s")
print(f"viscosity {1000 * mu[ok].max():.3f} -> {1000 * mu[ok].min():.3f} mPa s ({100 * (mu[ok].min() / mu[ok].max() - 1):+.0f}%)")
print(f"Hall flow {Q[ok].min():.0f}-{Q[ok].max():.0f} mL/min")
for name, dp in (("ICA", dpi), ("OA", dpa)):
    ratio = dp / Q                     # V per mL/min: the restriction's R * mu, in sensor units
    good = ok & (dp > 0.02)
    if good.sum() < 5:
        print(f"{name}: too few points"); continue
    slope, icpt = np.polyfit(mu[good] * 1000, ratio[good] * 1000, 1)
    r = np.corrcoef(mu[good], ratio[good])[0, 1]
    # Hagen-Poiseuille: ratio proportional to mu, i.e. intercept ~ 0
    pre = good & (tm < (tm[i_pour] if i_pour is not None else tm[len(tm) // 3]))
    post = good & (tm > tm[-1] - 60)
    chg = ratio[post].mean() / ratio[pre].mean() - 1 if pre.any() and post.any() else np.nan
    mchg = mu[post].mean() / mu[pre].mean() - 1 if pre.any() and post.any() else np.nan
    print(f"{name}: dP/Q vs mu r = {r:+.2f}; dP/Q changed {100 * chg:+.1f}% while mu changed {100 * mchg:+.1f}%; "
          f"line mV per (mL/min) = {slope:.3f} x mu[mPa s] {icpt:+.3f}")

fig, axs = plt.subplots(4, 1, figsize=(11, 10), sharex=True)
axs[0].plot(tm, Tw, color="#c0662b", lw=1.5); axs[0].set_ylabel("tank temp (°C)")
ax2 = axs[0].twinx(); ax2.plot(tm, 1000 * mu, color="0.5", ls="--", lw=1); ax2.set_ylabel("viscosity (mPa·s)", color="0.4")
axs[1].plot(tm, Q, color="#2a7f62"); axs[1].set_ylabel("Hall flow (mL/min)")
for dp, c, lab in ((dpi, "#d10f58", "ICA"), (dpa, "#0b1f4b", "OA")):
    axs[2].plot(tm, 1000 * dp, color=c, label=f"{lab} ΔV")
    r0 = np.nanmedian((dp / Q / mu)[ok][:12])
    axs[3].plot(tm, 1000 * dp / Q, color=c, label=f"{lab} ΔV ÷ Hall flow")
    axs[3].plot(tm, 1000 * r0 * mu, color=c, ls=":", lw=1, label=f"{lab} predicted ∝ μ(T)")
axs[2].set_ylabel("pressure − zero (mV)"); axs[2].legend(fontsize=8, frameon=False)
axs[3].set_ylabel("mV per mL/min"); axs[3].legend(fontsize=8, frameon=False, ncol=2)
axs[3].set_xlabel("time (s)")
for ax in axs:
    ax.spines[["top"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "warm_water_test.png", dpi=130)
print("wrote results/warm_water_test.png")
