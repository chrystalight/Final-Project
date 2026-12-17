"""The threshold sweep (as in fig_threshold_sweep.py), but on the 1 Dec trials only and around the
cut points fitted on them (see fig_threshold_validation.py): (a) OA cut swept with the reflux cut
fixed at its fitted value, (b) reflux cut swept with the OA cut fixed at its fitted value.
Shaded: the range where 1 Dec gives its best balanced accuracy along that line.  Trials where health monitoring flags the ICA cell
(no-gain or dead) are left out: the classifier would not give them a pass/fail verdict.
The fit is constrained so the expert passes their own standard: OA cut <= 1, reflux cut >= 1x. Writes results/fig_threshold_fit_sweep.png.
    python results/fig_threshold_fit_sweep.py"""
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
THR_PK = 0.0364          # only used to decide where the bolus is
BEFORE, AFTER = 5.0, 10.0
TODAY = {"134013": "good", "134253": "good", "134451": "bad"}



def conc(cal, A):
    """Absorbance to dye concentration (% of stock) through the cell's piecewise-linear calibration."""
    return np.array([100 * cal.fraction(a)[0] for a in A])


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
    return {"time": f"{m[2][6:8]} Dec {m[3][:2]}:{m[3][2:4]}", "hhmm": m[3][:4], "aim": m[1],
            "gain": c["gain_mode"], "truth": truth,
            "oa": np.trapezoid(np.clip(conc(CAL["A1"], A[w]), 0, None), t[w]),
            "ica": np.trapezoid(np.clip(conc(CAL["A0"], res[w]), 0, None), t[w])}


day1 = [feats(f) for f in sorted(glob.glob(str(DATA / "*aim-*_20261201-*[0-9].csv")))]
day1 = [d for d in day1 if d["hhmm"] < "2250"]           # small catheter only, as before
expert = next(d for d in day1 if d["hhmm"] == "2236")
train = [d for d in day1 if d is not expert]
test = [feats(str(DATA / f"A1_inject_4mLdye_aim-Both_20261216-{s}.csv")) for s in TODAY]
for d in train + test:
    d["x"], d["y"] = d["oa"] / expert["oa"], d["ica"] / expert["ica"]




def verdict(d, f, m):
    if d["x"] <= f:
        return "bad"
    if d["gain"] != "normal":
        return "unverified"
    return "good" if d["y"] <= m else "bad"


def rates(f, m):
    g = np.mean([verdict(d, f, m) == "good" for d in train if d["truth"] == "good"])
    b = np.mean([verdict(d, f, m) == "bad" for d in train if d["truth"] == "bad"])
    return g, b


flagged = [d for d in train if d["gain"] != "normal"]
train = [d for d in train if d["gain"] == "normal"]
print("left out (ICA cell flagged):", [f"{d['time']} {d['aim']} {d['truth']}" for d in flagged])

# Fit both cuts on the remaining 1 Dec trials (as in fig_threshold_validation.py)
GF = np.linspace(0.01, 1.0, 240)                       # expert passes: OA cut <= 1
GM = np.logspace(0, np.log10(20), 240)                  # expert passes: reflux cut >= 1x
S = np.array([[np.mean(rates(f, m)) for f in GF] for m in GM])
iy, ix = np.nonzero(S == S.max())
k = np.argmin((iy - iy.mean()) ** 2 + (ix - ix.mean()) ** 2)
# Every reflux cut from 1x up gives the same best verdicts, so keep the expert's own reflux (1x,
# the original rule) and take the middle of the best OA range at that reflux cut.
M_FIT = 1.0
row = np.array([np.mean(rates(f, M_FIT)) for f in GF])
okf = GF[row == row.max()]
F_FIT = (okf.min() + okf.max()) / 2
print(f"fitted (reflux kept at 1x): OA cut {F_FIT:.2f}, reflux cut {M_FIT:.2f}x; best balanced {S.max():.0%}; region OA "
      f"{GF[ix].min():.2f}-{GF[ix].max():.2f}, reflux {GM[iy].min():.2f}-{GM[iy].max():.2f}x; "
      f"hand-set scores {np.mean(rates(1 / 3, 1.0)):.0%}")
NG = sum(d["truth"] == "good" for d in train)
NB = len(train) - NG
fracs = np.linspace(0.01, 1.2, 600)
mults = np.logspace(np.log10(0.05), np.log10(20), 600)
sa = np.array([rates(f, M_FIT) for f in fracs])
sb = np.array([rates(F_FIT, m) for m in mults])

# OA cut only, from 0 to 1 (above 1 the expert would fail their own standard)
m = fracs <= 1
x, sc = fracs[m], sa[m]
bal = sc.mean(axis=1)
best = x[bal == bal.max()]
print(f"OA cut: best balanced {bal.max():.0%} from {best.min():.2f} to {best.max():.2f}; chosen {F_FIT:.2f}")
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.axvspan(best.min(), best.max(), color="0.9", zorder=0, label="Best on 1 Dec")
ax.step(x, 100 * sc[:, 0], where="mid", color=ms.BLUE, label=f"Good injections passed (of {NG})")
ax.step(x, 100 * sc[:, 1], where="mid", color=ms.ORANGE, label=f"Bad injections failed (of {NB})")
ax.axvline(F_FIT, color="k", ls="--", lw=1, label=f"Chosen value ({F_FIT:.2f})")
ax.set_xlabel("OA cut (fraction of the expert's OA area)")
ax.set_ylabel("Correct verdicts, 1 Dec (%)")
ax.set_xlim(0, 1)
ax.set_ylim(0, 105)
ax.legend(loc="lower left", fontsize=8)
fig.tight_layout()
fig.savefig(HERE / "fig_threshold_fit_sweep.png")
print("wrote results/fig_threshold_fit_sweep.png")
