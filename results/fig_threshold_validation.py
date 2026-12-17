"""Set the two cut points on the 1 Dec trials, then test them on the 16 Dec re-test.
Features: OA and ICA dye-concentration areas (16 Dec: background dye taken off, see RUN_REF) (5 s before to 10 s after the bolus, ICA drift removed),
each divided by the expert benchmark's (1 Dec 22:36). Pass = OA ratio above the OA cut and ICA
ratio at or below the reflux cut (ICA cell must be in normal gain, else 'unverified').
Training: 1 Dec small-catheter trials, expert and trials with a flagged ICA cell excluded. Reflux
cut fixed at 1x (the expert's own ICA area); OA cut = middle of the range with the best balanced
accuracy (mean of good-passed and bad-failed rates), kept <= 1. Test: the ten unflagged 16 Dec injections.
Writes results/fig_threshold_validation.png.
    python results/fig_threshold_validation.py"""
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
# 16 Dec test injections and their true labels (16:14, labelled "GOOD", and 16:09, labelled
# "good_but_not_that_good", were both bad, per the operator).
TODAY = {"134013": "good", "134253": "good", "134451": "bad", "155608": "good", "155722": "good",
         "160406": "bad", "160628": "bad", "160911": "bad", "161252": "bad", "161412": "bad"}
TEST_FILES = sorted(p.name for p in DATA.glob("A1_inject_*_20261216-*.csv")
                    if "processed" not in p.name and p.stem[-6:] in TODAY)
TEST_FILES.sort(key=lambda n: n[-10:])     # time order
# 1 Dec: fresh clear water for every trial, so each trial's own baseline is clear water.
# 16 Dec: consecutive trials in the same water, so dye builds up. Each trial is measured against
# the clear baseline of the first trial of its run (cells untouched since), and the background
# concentration just before the injection is taken off. The ICA cell was repaired between the two
# runs, so the reference was re-taken: 13:40 for the first run, 15:56 for the second.
RUN_REF = {"1340": "134013", "1556": "155608"}   # run start (hhmm) -> reference trial
# Left out of the test set: 15:35, 15:48 and 16:10 (bubble detection flagged the OA cell), the
# 15:58 pump-off zero, the 16:15 deliberate bubble test (health monitoring), and 16:17 (accidental,
# continuous bubbling: not a realistic test condition).



def conc(cal, A, A_bg=0.0):
    """Absorbance (against the trial's own baseline) to dye concentration added by the injection
    (% of stock), through the cell's piecewise-linear calibration, on a background of absorbance
    A_bg against clear water."""
    return np.array([100 * cal.excess(a, A_bg) for a in A])


REF_I0 = {}   # run reference trial -> {"OA": I0, "ICA": I0}


def run_ref(day, hms):
    if day != "20261216":
        return None
    starts = [h for h in RUN_REF if h <= hms[:4]]
    return RUN_REF[max(starts)] if starts else None


def feats(f):
    inp = ia.read_trace_inputs(f)
    t = np.array(ia.read_trace(f)[0])
    m = re.search(r"aim-(\w+?)_(\d{8})-(\d{6})", f)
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
    ref = run_ref(m[2], m[3])
    if ref == m[3]:
        REF_I0[ref] = {"OA": o["I0_V"], "ICA": c["I0_V"]}
    bg = {k: ia.background_absorbance(REF_I0[ref][k], r[k]["I0_V"]) if ref else 0.0 for k in r}
    truth = TODAY.get(m[3]) if m[2] == "20261216" else ("good" if m[1] == "OA" else "bad")
    return {"time": f"{m[2][6:8]} Dec {m[3][:2]}:{m[3][2:4]}", "hhmm": m[3][:4], "aim": m[1],
            "gain": c["gain_mode"], "truth": truth,
            "bg_oa": bg["OA"], "bg_ica": bg["ICA"],
            "oa": np.trapezoid(np.clip(conc(CAL["A1"], A[w], bg["OA"]), 0, None), t[w]),
            "ica": np.trapezoid(np.clip(conc(CAL["A0"], res[w], bg["ICA"]), 0, None), t[w])}


day1 = [feats(f) for f in sorted(glob.glob(str(DATA / "*aim-*_20261201-*[0-9].csv")))]
day1 = [d for d in day1 if d["hhmm"] < "2250"]           # small catheter only, as before
expert = next(d for d in day1 if d["hhmm"] == "2236")
train = [d for d in day1 if d is not expert and d["gain"] == "normal"]   # flagged ICA cell: no verdict
test = [feats(str(DATA / f)) for f in TEST_FILES]
for d in train + test:
    d["x"], d["y"] = d["oa"] / expert["oa"], d["ica"] / expert["ica"]


def verdict(d, f, m):
    if d["x"] <= f:
        return "bad"
    if d["gain"] != "normal":
        return "unverified"
    return "good" if d["y"] <= m else "bad"


def balanced(trials, f, m):
    g = [verdict(d, f, m) == "good" for d in trials if d["truth"] == "good"]
    b = [verdict(d, f, m) == "bad" for d in trials if d["truth"] == "bad"]
    return (np.mean(g) + np.mean(b)) / 2


# Reflux cut fixed at the expert's own ICA area (1x); OA cut fitted on 1 Dec, kept <= 1 so the
# expert passes: the middle of the range with the best balanced accuracy.
m_fit = 1.0
F = np.linspace(0.01, 1.0, 1000)
S = np.array([balanced(train, f, m_fit) for f in F])
best = F[S == S.max()]
f_fit = (best.min() + best.max()) / 2
print(f"Training (1 Dec, n={len(train)}): best balanced accuracy {S.max():.0%} for OA cut "
      f"{best.min():.2f}-{best.max():.2f}; chosen {f_fit:.2f} (OA threshold {f_fit * expert['oa']:.3f}, "
      f"reflux limit {expert["ica"]:.3f} %·s of concentration)")
for name, ts in (("Training", train), ("Test", test)):
    print(f"\n{name}:")
    for d in ts:
        v = verdict(d, f_fit, m_fit)
        print(f"  {d['time']} {d['aim']:4s} {d['gain'][:4]:4s} truth {d['truth']:4s} OA {d['x']:.2f} ICA "
              f"{d['y']:.2f}  bg A {d['bg_oa']:.3f}/{d['bg_ica']:.3f}  verdict: {v:10s} {'OK' if v == d['truth'] else '--'}")
in_region = {tuple(verdict(d, f, m_fit) for d in test) for f in best}
print("\nTest verdicts across the whole best training region:", in_region)

fig, ax = plt.subplots(figsize=(7, 5))
ax.fill_between([f_fit, 3], -0.02, m_fit, color=ms.GREEN, alpha=0.12, lw=0, zorder=0)
ax.axvline(f_fit, color="k", ls="--", lw=1, label=f"OA cut ({f_fit:.2f} of expert's), set on 1 Dec")
ax.axhline(m_fit, color="k", ls=":", lw=1, label="Reflux cut (expert's ICA area)")
style = {"good": (ms.BLUE, "o"), "bad": (ms.ORANGE, "s")}
for ts, fill, setlab in ((train, True, "1 Dec (training)"), (test, False, "16 Dec (test)")):
    for truth in ("good", "bad"):
        pts = [d for d in ts if d["truth"] == truth]
        c, mk = style[truth]
        ax.scatter([d["x"] for d in pts], [d["y"] for d in pts], s=60 if fill else 110, marker=mk,
                   facecolor=c if fill else "none", edgecolor=c, lw=1.5, zorder=3,
                   label=f"{setlab}, {truth}")
ax.scatter(1, 1, marker="*", s=200, color="k", zorder=5, label="Expert benchmark")
ax.set_yscale("symlog", linthresh=0.1)
ax.set_xlim(-0.05, 2)
ax.set_ylim(-0.02, 100)
ax.text(1.95, 0.02, "Pass region", ha="right", color=ms.GREEN, fontsize=9)
ax.set_xlabel("OA area / expert's OA area")
ax.set_ylabel("ICA area / expert's ICA area")
ax.legend(loc="upper right", fontsize=8)
fig.tight_layout()
fig.savefig(HERE / "fig_threshold_validation.png")
print("wrote results/fig_threshold_validation.png")
