"""Two report figures, using the same steps as make_figures.ica_spill.
fig_features.png: the two injection-assessment features on the 16 Dec 13:44 junction injection
(healthy cells): (a) OA area and bolus time, (b) ICA area (drift removed). Each area is the
absorbance above zero from 5 s before to 10 s after the bolus.
fig_drift.png: the ICA drift removal on the 1 Dec 22:36 expert injection (dim ICA cell, large
drift): (a) quadratic fitted away from the bolus, (b) after subtraction.
    python results/fig_features.py"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import injection_analysis as ia  # noqa: E402
import matlab_style as ms  # noqa: E402

ms.use()
DATA = HERE.parent / "injection_data"
cp = ia.default_calibration_paths()
fc = ia.load_flow_calibration(ia.default_flow_calibration_paths())


AREA_BEFORE, AREA_AFTER = 5.0, 10.0   # s either side of the bolus


CAL_OA, CAL_ICA = ia.load_calibration(cp, "A1"), ia.load_calibration(cp, "A0")


def features(name, dye_mL, ref=None):
    """ref: the run's clear-water reference trial (16 Dec consecutive trials); its baseline gives
    this trial's background absorbance, and the background concentration is taken off."""
    f = str(DATA / name)
    inp = ia.read_trace_inputs(f)
    t = np.array(ia.read_trace(f)[0])
    zeros = {"OA": ia.read_trace_zero(f), "ICA": inp.get("ica_pressure_zero_V", [None])[0]}
    o = ia.analyze(t, inp["ads_A1_V"], ia.load_calibration(cp, "A1"), dye_mL, None, 0.05, 5,
                   pressure_V=inp["ads_A2_V"], flow_cal=fc, zero_V=zeros["OA"])
    c = ia.analyze(t, inp["ads_A0_V"], ia.load_calibration(cp, "A0"), dye_mL, None, 0.05, 5,
                   pressure_V=inp["ads_A3_V"], flow_cal=fc, zero_V=zeros["ICA"])
    r = {"t": t, "A_oa": np.array(o["A"]), "D": np.array(c["A_detect"]), "I0": (o["I0_V"], c["I0_V"])}
    bg_oa = bg_ica = 0.0
    if ref is not None:
        bg_oa = ia.background_absorbance(ref["I0"][0], o["I0_V"])
        bg_ica = ia.background_absorbance(ref["I0"][1], c["I0_V"])
    after = np.arange(len(t)) > o["baseline_end"]
    r["i_pk"] = np.flatnonzero(after)[np.argmax(r["A_oa"][after])]
    r["tb"] = t[o["peak_index"]]
    tb = r["tb"]
    r["fit"] = (t < tb - 6) | (t > tb + 12)
    r["drift"] = np.polyval(np.polyfit(t[r["fit"]] / 60, r["D"][r["fit"]], 2), t / 60)
    r["res"] = r["D"] - r["drift"]
    win = (t >= tb - 4) & (t <= tb + 4)
    r["i_ica"] = np.flatnonzero(win)[np.argmax(r["res"][win])]
    aw = (t >= tb - AREA_BEFORE) & (t <= tb + AREA_AFTER)
    r["aw"] = aw
    # concentration (% of stock) through each cell's calibration; the areas are taken of this
    r["C_oa"] = np.array([100 * CAL_OA.excess(a, bg_oa) for a in r["A_oa"]])
    r["C_ica"] = np.array([100 * CAL_ICA.excess(a, bg_ica) for a in r["res"]])
    r["oa_area"] = np.trapezoid(np.clip(r["C_oa"][aw], 0, None), t[aw])
    r["ica_area"] = np.trapezoid(np.clip(r["C_ica"][aw], 0, None), t[aw])
    print(f"{name}: OA area {r['oa_area']:.3f}, ICA area {r['ica_area']:.3f}; OA peak {r['A_oa'][r['i_pk']]:.4f}, bolus {tb:.1f} s, "
          f"ICA peak {r['res'][r['i_ica']]:.4f} at {t[r['i_ica']]:.1f} s")
    return r


def bolus_line(axs, tb, y):
    for ax in axs:
        ax.axvline(tb, color=ms.RED, ls=":", lw=1)
    axs[0].text(tb + 0.5, y, f"Bolus time ({tb:.1f} s)", color=ms.RED, fontsize=9)


# ---- feature figure: good (15:56) and bad junction (13:44) injections, 16 Dec ----
TRIALS = (("Good injection (16 Dec, 15:56)",
           "A1_inject_unknownmLdye_aim-really_no_bubble_good_injection_20261216-155608.csv"),
          ("Bad injection (16 Dec, 13:44)", "A1_inject_4mLdye_aim-Both_20261216-134451.csv"))
fig, axs = plt.subplots(2, 2, figsize=(12, 6), sharex=True, sharey=True)
for j, (title, name) in enumerate(TRIALS):
    # 13:44 is in the 13:40 run (same water): measured against 13:40's clear baseline
    ref = features("A1_inject_4mLdye_aim-Both_20261216-134013.csv", 0.5) if "1344" in name else None
    r = features(name, 0.5, ref)
    t, tb, aw = r["t"], r["tb"], r["aw"]
    for i, (y, c, lab) in enumerate(((r["C_oa"], ms.BLUE, "OA"), (r["C_ica"], ms.ORANGE, "ICA"))):
        ax = axs[i, j]
        ax.axvspan(tb - AREA_BEFORE, tb + AREA_AFTER, color="0.92", zorder=0, label="Area window")
        ax.fill_between(t[aw], 0, np.clip(y[aw], 0, None), color=c, alpha=0.35, lw=0,
                        label=f"{lab} area ({r[lab.lower() + '_area']:.1f} %·s)")
        ax.plot(t, y, color=c, label=f"{lab} concentration" + (", drift removed" if lab == "ICA" else ""))
        ax.axvline(tb, color=ms.RED, ls=":", lw=1, label="Bolus time")
        ax.axhline(0, color="0.5", lw=0.6)
        ax.legend(loc="upper right", fontsize=8)
        ax.set_title(f"({'ab'[j] if i == 0 else 'cd'[j]}) {title}: {lab} cell")
    axs[1, j].set_xlabel("Time (s)")
for ax in axs[:, 0]:
    ax.set_ylabel("Dye concentration (% of stock)")
axs[0, 0].set_ylim(-2, 11)
axs[0, 0].set_xlim(0, 45)   # the 15:56 recording is 45 s long
fig.tight_layout()
fig.savefig(HERE / "fig_features.png")
print("wrote results/fig_features.png")

# ---- the other good injection today (13:40, injected late), same style ----
r = features("A1_inject_4mLdye_aim-Both_20261216-134013.csv", 0.5)
t, tb, aw = r["t"], r["tb"], r["aw"]
fig, axs = plt.subplots(2, 1, figsize=(6, 6), sharex=True, sharey=True)
for i, (y, c, lab) in enumerate(((r["C_oa"], ms.BLUE, "OA"), (r["C_ica"], ms.ORANGE, "ICA"))):
    ax = axs[i]
    ax.axvspan(tb - AREA_BEFORE, tb + AREA_AFTER, color="0.92", zorder=0, label="Area window")
    ax.fill_between(t[aw], 0, np.clip(y[aw], 0, None), color=c, alpha=0.35, lw=0,
                    label=f"{lab} area ({r[lab.lower() + '_area']:.1f} %·s)")
    ax.plot(t, y, color=c, label=f"{lab} concentration" + (", drift removed" if lab == "ICA" else ""))
    ax.axvline(tb, color=ms.RED, ls=":", lw=1, label="Bolus time")
    ax.axhline(0, color="0.5", lw=0.6)
    ax.legend(loc="upper right", fontsize=8)
    ax.set_title(f"({'ab'[i]}) Good injection (16 Dec, 13:40): {lab} cell")
    ax.set_ylabel("Dye concentration (% of stock)")
axs[1].set_xlabel("Time (s)")
axs[0].set_ylim(-2, 11)
axs[0].set_xlim(0, 60)
fig.tight_layout()
fig.savefig(HERE / "fig_features_1340.png")
print("wrote results/fig_features_1340.png")

# ---- drift figure (filtering): the expert injection, dim ICA cell ----
r = features("A1_inject_0.25mLdye_aim-OA_20261201-223640.csv", 0.25)
t, tb = r["t"], r["tb"]
fig, axs = plt.subplots(2, 1, figsize=(8, 5.8), sharex=True)
ax = axs[0]
ax.axvspan(tb - 6, tb + 12, color="0.9", zorder=0, label="Left out of drift fit")
ax.plot(t, r["D"], color=ms.ORANGE, label="ICA absorbance")
ax.plot(t, r["drift"], "k--", lw=1, label="Fitted drift (quadratic)")
ax.set_ylabel("Absorbance")
ax.set_title("(a) ICA absorbance with the fitted drift")
ax.legend(loc="upper right")
ax = axs[1]
ax.plot(t, r["res"], color=ms.ORANGE, label="ICA absorbance, drift removed")
ax.axhline(0, color="0.5", lw=0.6)
ax.set_ylim(-0.01, 0.025)
ax.set_ylabel("Absorbance")
ax.set_xlabel("Time (s)")
ax.set_title("(b) After the drift is subtracted")
ax.legend(loc="upper right")
bolus_line(axs, tb, -0.10)
axs[-1].set_xlim(0, 60)
fig.tight_layout()
fig.savefig(HERE / "fig_drift.png")
print("wrote results/fig_drift.png")
