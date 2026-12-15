"""Should the expert benchmark use dye concentration (from the optical calibration) instead of
absorbance? Takes the 1 Dec small-catheter injections (same set as make_figures.py), converts
each OA-cell trace to % straight dye through the 30 Nov dilution-series curve, and compares:
  1. the known-good injections' OA traces in absorbance and in % dye
  2. where their peaks sit on the calibration curve (linear part or flattened part)
  3. every injection's OA peak / expert's OA peak, absorbance vs concentration
Writes results/concentration_vs_absorbance.png.
    python results/concentration_vs_absorbance.py"""
import csv
import glob
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import injection_analysis as ia  # noqa: E402

CAL = ia.load_calibration(ia.default_calibration_paths(), "A1")   # OA cell is on A1
feats = {r["time"]: r for r in csv.DictReader(open(HERE / "injection_features.csv", newline=""))}
EXPERT = next(k for k, r in feats.items() if r["expert"] == "1")
THR = 1 / 3

trials = {}
for f in sorted(glob.glob(str(HERE.parent / "injection_data" / "*aim-*_20261201-*[0-9].csv"))):
    m = re.search(r"inject_([\d.]+)mLdye_aim-(\w+)_\d+-(\d{6})", f)
    key, hhmm = m[3], m[3][:4]
    if hhmm not in feats:                        # small-catheter set only (as make_figures.py)
        continue
    t, _, _ = ia.read_trace(f)
    inp = ia.read_trace_inputs(f)
    r = ia.analyze(t, inp["ads_A1_V"], CAL, float(m[1]))
    b = r["baseline_end"] + 1
    A, c = r["A"], [x * 100 for x in r["fraction"]]
    ip = max(range(b, len(A)), key=lambda i: A[i])
    trials[key] = {"aim": m[2], "t": t, "A": A, "c": c, "ip": ip, "pA": A[ip], "pc": c[ip],
                    "verdict": feats[hhmm]["verdict"], "hhmm": hhmm, "inj": float(m[1])}

EXPERT = next(k for k, v in trials.items() if v["hhmm"] == EXPERT)
# 21:08:11 is left out of the trace panels: bubbles through its baseline and the light never
# recovers within the 30 s recording, so its "peak" is the last sample and lies above the
# calibrated range (A 0.38 > 0.25). It is still in the ratio panel, flagged.
UNCLEAN = {k for k, v in trials.items() if v["pA"] > CAL.max_A}
good = [k for k, v in trials.items() if v["verdict"] == "good" and k not in UNCLEAN]
ex = trials[EXPERT]
COL = {"OA": "#1f8a9a", "Both": "#c0662b", "ICA": "#7a3db8"}

fig, axs = plt.subplots(2, 2, figsize=(12, 8.2))
(a1, a2), (a3, a4) = axs
for k in good:
    v = trials[k]
    tt = [x - v["t"][v["ip"]] for x in v["t"]]            # align on the peak
    lw, z = (3, 4) if k == EXPERT else (1.4, 2)
    lab = f"{k[:2]}:{k[2:4]}:{k[4:]} aim {v['aim']}, {v['inj']} mL" + ("  (expert)" if k == EXPERT else "")
    a1.plot(tt, v["A"], color=COL[v["aim"]], lw=lw, zorder=z, label=lab)
    a2.plot(tt, v["c"], color=COL[v["aim"]], lw=lw, zorder=z)
for ax, yl, title in ((a1, "absorbance A = log₁₀(I₀/I)", "Good injections, OA cell: absorbance"),
                      (a2, "dye concentration (% straight dye)", "Same traces through the calibration curve")):
    ax.set_xlim(-8, 20)
    ax.set_xlabel("time from peak (s)")
    ax.set_ylabel(yl)
    ax.set_title(title, loc="left", fontsize=11)
    ax.axhline(0, color="0.7", lw=0.8)
a1.legend(fontsize=7.5, frameon=False, loc="center right")
a1.annotate("bubble (22:21:17)", xy=(2.3, -0.45), xytext=(-7.5, -0.3), fontsize=8, color="0.3",
            arrowprops=dict(arrowstyle="->", color="0.5"))
a1.text(-7.6, -0.52, "left out: " + ", ".join(f"{k[:2]}:{k[2:4]}:{k[4:]}" for k in sorted(UNCLEAN))
        + "\n(no clean pulse; peak above calibrated range)", fontsize=7.5, color="#b03a2e", va="bottom")


# calibration curve with every good peak on it
px, pa = zip(*CAL.points)
a3.plot([x * 100 for x in CAL.xs], CAL.As, "-", color="0.3", lw=2, label="OA calibration curve (30 Nov)")
a3.plot([x * 100 for x in px], pa, "o", color="0.3", mfc="white", mew=1.5)
s0 = CAL.slope_at(0.0) / 100
a3.plot([0, CAL.max_fraction * 100], [0, s0 * CAL.max_fraction * 100], "--", color="0.6", lw=1,
        label="initial (Beer–Lambert) slope")
for k in good:
    v = trials[k]
    a3.plot(v["pc"], v["pA"], "*" if k == EXPERT else "o", ms=16 if k == EXPERT else 8,
            color=COL[v["aim"]], mec="k", zorder=4)
a3.set_xlabel("dye concentration (% straight dye)")
a3.set_ylabel("absorbance")
a3.set_title("Where the good peaks sit on the calibration curve", loc="left", fontsize=11)
a3.set_xlim(0, CAL.max_fraction * 100 * 1.05)
a3.set_ylim(0, CAL.max_A * 1.1)
a3.legend(fontsize=8, frameon=False, loc="lower right")

# ratio to the expert: absorbance vs concentration, every injection
for k, v in trials.items():
    rA, rc = v["pA"] / ex["pA"], v["pc"] / ex["pc"]
    a4.plot(min(max(rA, 0.003), 4.5), min(max(rc, 0.003), 4.5), "*" if k == EXPERT else "o",
            ms=16 if k == EXPERT else 8, color="white" if k in UNCLEAN else COL[v["aim"]],
            mec=COL[v["aim"]] if k in UNCLEAN else "k", mew=2 if k in UNCLEAN else 1, zorder=3)
    if k in UNCLEAN:
        a4.annotate(f"{k[:2]}:{k[2:4]}: off scale\n({rA:.1f}× in A, {rc:.1f}× in %)", xy=(4.5, 4.5),
                    xytext=(0.45, 1.6), fontsize=7.5, color="#b03a2e", arrowprops=dict(arrowstyle="->", color="#b03a2e"))
a4.plot([0.003, 5], [0.003, 5], color="0.6", lw=1)
a4.axvline(THR, color="#b03a2e", ls="--", lw=1)
a4.axhline(THR, color="#b03a2e", ls="--", lw=1)
a4.set_xscale("log"); a4.set_yscale("log")
a4.set_xlim(0.003, 5); a4.set_ylim(0.003, 5)
a4.set_xlabel("OA peak ÷ expert's, in absorbance (current rule)")
a4.set_ylabel("OA peak ÷ expert's, in concentration")
a4.set_title("Does the ⅓-of-expert rule change? (dashed = ⅓)", loc="left", fontsize=11)
for aim in ("OA", "Both", "ICA"):
    a4.plot([], [], "o", color=COL[aim], mec="k", label=f"aimed at {aim}")
a4.legend(fontsize=8, frameon=False, loc="upper left")
for ax in axs.flat:
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "concentration_vs_absorbance.png", dpi=150)

print(f"OA calibration: {CAL.describe()}")
print(f"expert {EXPERT}: peak A {ex['pA']:.4f}, {ex['pc']:.2f}% dye")
print("time aim  verdict     peakA   peak%   A/exp  c/exp  hitA hitC")
flips = 0
for k, v in sorted(trials.items()):
    rA, rc = v["pA"] / ex["pA"], v["pc"] / ex["pc"]
    flips += (rA >= THR) != (rc >= THR)
    over = "  ABOVE CALIBRATED RANGE (% clamped)" if v["pA"] > CAL.max_A else ""
    print(f"{k} {v['aim']:4s} {v['verdict']:10s} {v['pA']:7.4f} {v['pc']:7.2f} {rA:6.2f} {rc:6.2f} "
          f"{'Y' if rA >= THR else '-':>4} {'Y' if rc >= THR else '-':>4}{over}")
print(f"{len(trials)} injections, {flips} change hit/miss when the rule uses concentration")
print("wrote results/concentration_vs_absorbance.png")
