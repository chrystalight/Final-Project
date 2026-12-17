"""How much do the two thresholds matter? Area classifier (absorbance area from 5 s before to
10 s after the bolus; ICA drift removed), thresholds from the expert benchmark (1 Dec 22:36).
(a) Sweep the OA fraction (OA threshold = fraction x expert's OA area), reflux limit fixed at
the expert's ICA area. (b) Sweep the reflux limit (multiple of the expert's ICA area), OA
fraction fixed at 1/3. Counts correct verdicts over the 1 Dec small-catheter trials plus the
16 Dec re-test (expert excluded); 'unverified' (ICA cell in no-gain mode) counts as not correct.
Writes results/fig_threshold_sweep.png.
    python results/fig_threshold_sweep.py"""
import glob
import re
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
CAL = {"A0": ia.load_calibration(cp, "A0"), "A1": ia.load_calibration(cp, "A1")}
CELLS = {"OA": ("ads_A1_V", "A1", "ads_A2_V"), "ICA": ("ads_A0_V", "A0", "ads_A3_V")}
THR_PK = 0.0364          # only used to decide where the bolus is (OA pulse or ICA pulse)
BEFORE, AFTER = 5.0, 10.0
TODAY = {"134013": "good", "134253": "good", "134451": "bad"}   # 16 Dec re-test, as observed


def feats(f):
    inp = ia.read_trace_inputs(f)
    t = np.array(ia.read_trace(f)[0])
    m = re.search(r"aim-(\w+)_(\d+)-(\d+)", f)
    zeros = {"OA": ia.read_trace_zero(f), "ICA": inp.get("ica_pressure_zero_V", [None])[0]}
    r = {c: ia.analyze(t, inp[col], CAL[k], 0.5, None, 0.05, 5, pressure_V=inp[p], flow_cal=fc,
                       zero_V=zeros[c]) for c, (col, k, p) in CELLS.items()}
    o, c = r["OA"], r["ICA"]
    A = np.array(o["A"])
    tb = (t[o["peak_index"]] if A[o["baseline_end"] + 1:].max() > THR_PK
          else t[c["peak_index"]] if c["detected"] else 12.0)
    D = np.array(c["A_detect"])
    fit = (t < tb - 6) | (t > tb + 12)
    res = D - np.polyval(np.polyfit(t[fit] / 60, D[fit], 2), t / 60)
    w = (t >= tb - BEFORE) & (t <= tb + AFTER)
    truth = TODAY.get(m[3]) if m[2] == "20261216" else ("good" if m[1] == "OA" else "bad")
    return {"time": m[3][:4], "day": m[2], "gain": c["gain_mode"], "truth": truth,
            "oa": np.trapezoid(np.clip(A[w], 0, None), t[w]),
            "ica": np.trapezoid(np.clip(res[w], 0, None), t[w])}


day1 = [feats(f) for f in sorted(glob.glob(str(DATA / "*aim-*_20261201-*[0-9].csv")))]
day1 = [d for d in day1 if d["time"] < "2250"]          # small catheter only, as before
expert = next(d for d in day1 if d["time"] == "2236")
trials = [d for d in day1 if d is not expert] + [feats(str(DATA / f"A1_inject_4mLdye_aim-Both_20261216-{s}.csv"))
                                                  for s in TODAY]


def score(oa_frac, ica_mult):
    """(good injections passed, bad injections failed)."""
    n = [0, 0]
    for d in trials:
        if d["oa"] <= oa_frac * expert["oa"]:
            v = "bad"
        elif d["gain"] != "normal":
            v = "unverified"
        else:
            v = "good" if d["ica"] <= ica_mult * expert["ica"] else "bad"
        if v == d["truth"]:
            n[d["truth"] == "bad"] += 1
    return tuple(n)


fracs = np.linspace(0.01, 1.2, 600)
mults = np.logspace(np.log10(0.05), np.log10(20), 600)
sa = np.array([score(f, 1.0) for f in fracs])
sb = np.array([score(1 / 3, m) for m in mults])
N = len(trials)
NG = sum(d["truth"] == "good" for d in trials)
NB = N - NG


def plateau(x, s, x0):
    """The run of x around x0 that gives the same score as x0."""
    i0 = np.argmin(abs(x - x0))
    lo = hi = i0
    while lo > 0 and (s[lo - 1] == s[i0]).all():
        lo -= 1
    while hi < len(x) - 1 and (s[hi + 1] == s[i0]).all():
        hi += 1
    return x[lo], x[hi], tuple(s[i0])


pa, pb = plateau(fracs, sa, 1 / 3), plateau(mults, sb, 1.0)
for name, x, sc, p, unit in (("OA fraction", fracs, sa, pa, ""), ("Reflux limit", mults, sb, pb, "x")):
    print(f"{name}: chosen gives good {p[2][0]}/{NG}, bad {p[2][1]}/{NB}; unchanged from "
          f"{p[0]:.2f}{unit} to {p[1]:.2f}{unit}")
    for i in range(1, len(x)):
        if (sc[i] != sc[i - 1]).any():
            print(f"   at {x[i]:.3f}{unit}: good {sc[i][0]}/{NG}, bad {sc[i][1]}/{NB}")
fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
for ax, x, sc, p, x0, lab in ((axs[0], fracs, sa, pa, 1 / 3, "OA threshold (fraction of the expert's OA area)"),
                              (axs[1], mults, sb, pb, 1.0, "Reflux limit (multiple of the expert's ICA area)")):
    ax.axvspan(p[0], p[1], color="0.9", zorder=0, label="Same verdicts as the chosen value")
    ax.step(x, 100 * sc[:, 0] / NG, where="mid", color=ms.BLUE, label=f"Good injections passed (of {NG})")
    ax.step(x, 100 * sc[:, 1] / NB, where="mid", color=ms.ORANGE, label=f"Bad injections failed (of {NB})")
    ax.axvline(x0, color="k", ls="--", lw=1, label="Chosen value")
    ax.set_xlabel(lab)
    ax.set_ylim(0, 105)
axs[0].legend(loc="lower left", fontsize=8)
axs[0].set_ylabel("Correct verdicts (%)")
axs[0].set_xlim(0, 1.2)
axs[1].set_xscale("log")
axs[0].set_title("(a) OA threshold")
axs[1].set_title("(b) Reflux limit")
fig.tight_layout()
fig.savefig(HERE / "fig_threshold_sweep.png")
print("wrote results/fig_threshold_sweep.png")
