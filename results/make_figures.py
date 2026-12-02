"""Slide figures from the labelled injection trials (injection_data/*aim-*.csv).
Run from the project folder:  python results/make_figures.py"""
import csv
import glob
import math
import re
import statistics
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import injection_analysis as ia  # noqa: E402

COL = {"ICA": "#7a3db8", "OA": "#1f8a9a", "Both": "#c0662b"}
cp = ia.default_calibration_paths()
fc = ia.load_flow_calibration(ia.default_flow_calibration_paths())
CAL = {"A0": ia.load_calibration(cp, "A0"), "A1": ia.load_calibration(cp, "A1")}
CELLS = {"OA": ("ads_A1_V", "A1", "ads_A2_V"), "ICA": ("ads_A0_V", "A0", "ads_A3_V")}
def usable(r):
    """Gating: a cell is used unless it's too dark (under ~25 ADC steps) or its baseline is
    too noisy to see a pulse. Low-gain mode (feedback resistor not connected) is still used:
    the threshold comes from the trial's own noise."""
    return r["gain_mode"] != "dead" and r["sigma_base_A"] < 0.05


def load(f):
    inp = ia.read_trace_inputs(f)
    t, _, _ = ia.read_trace(f)
    m = re.search(r"inject_([\d.]+)mLdye_aim-(\w+)_(\d+)-(\d+)", f)
    zeros = {"OA": ia.read_trace_zero(f), "ICA": inp.get("ica_pressure_zero_V", [None])[0]}
    res = {}
    for cell, (col, c, pcol) in CELLS.items():
        res[cell] = ia.analyze(t, inp[col], CAL[c], float(m[1]), None, 0.05, 5,
                               pressure_V=inp[pcol], flow_cal=fc, zero_V=zeros[cell])
    return {"file": Path(f).name, "aim": m[2], "inj": float(m[1]), "time": m[4][:4],
            "t": t, "inp": inp, **res}


trials = [load(f) for f in sorted(glob.glob(str(HERE.parent / "injection_data" / "*aim-*[0-9].csv")))]


def peak(r):
    return max(r["A"][r["baseline_end"] + 1:])


# ---- 1. classification: OA cell peak absorbance by aim, with leave-one-out threshold ----
order = ["ICA", "Both", "OA"]
ys = [peak(tr["OA"]) for tr in trials]
labels = [tr["aim"] == "ICA" for tr in trials]
correct = 0
for i in range(len(trials)):
    ica = [y for j, (y, l) in enumerate(zip(ys, labels)) if j != i and l]
    other = [y for j, (y, l) in enumerate(zip(ys, labels)) if j != i and not l]
    thr = math.sqrt(max(ica) * min(other))  # midway on the log scale
    correct += (ys[i] < thr) == labels[i]
thr_all = math.sqrt(max(y for y, l in zip(ys, labels) if l) * min(y for y, l in zip(ys, labels) if not l))
fig, ax = plt.subplots(figsize=(7, 4.5), dpi=150)
for i, a in enumerate(order):
    v = [y for y, tr in zip(ys, trials) if tr["aim"] == a]
    xs = [i + (k - (len(v) - 1) / 2) * 0.08 for k in range(len(v))]
    ax.scatter(xs, v, s=70, color=COL[a], edgecolor="k", zorder=3)
ax.axhline(thr_all, color="#b03a2e", ls="--", lw=1.5)
ax.text(2.55, thr_all * 1.08, f"decision threshold A = {thr_all:.3f}", color="#b03a2e", ha="right",
        va="bottom", fontsize=9)
ax.set_yscale("log")
ax.set_xticks(range(3), [f"Catheter aimed at\n{a} (n={sum(t['aim'] == a for t in trials)})" for a in order])
ax.set_ylabel("Peak absorbance in the OA cell")
ax.set_title(f"Did dye reach the OA?  Leave-one-out: {correct} / {len(trials)} correct (ICA vs not-ICA)",
             fontsize=11)
ax.grid(axis="y", which="both", alpha=0.3)
ax.set_xlim(-0.6, 2.6)
fig.tight_layout()
fig.savefig(HERE / "oa_peak_by_aim.png")

# ---- 2. OA cell traces, one per aim ----
fig, ax = plt.subplots(figsize=(7, 4.5), dpi=150)
for a, key in {"ICA": "205144", "Both": "210920", "OA": "211338"}.items():
    tr = next(t for t in trials if key in t["file"])
    ax.plot(tr["t"], tr["OA"]["A"], color=COL[a], lw=2, label=f"aimed at {a}")
ax.axvspan(0, 5, color="#ddd", alpha=0.6)
ax.text(2.5, ax.get_ylim()[1] * 0.95, "baseline", ha="center", va="top", fontsize=9)
ax.axhline(0, color="k", lw=0.6)
ax.set_xlabel("Time (s)")
ax.set_ylabel("Absorbance in the OA cell")
ax.legend()
ax.set_title("OA cell response to 0.5 mL dye, by catheter position", fontsize=11)
fig.tight_layout()
fig.savefig(HERE / "oa_traces_by_aim.png")

# ---- 3. filtering, before and after, on a bubbly trace ----
tr = next(t for t in trials if "211338" in t["file"])
r = tr["OA"]
raw_A = [math.log10(r["I0_V"] / max(v, 1e-6)) for v in tr["inp"]["ads_A1_V"]]
old = ia.moving_average(ia.median_filter(tr["inp"]["ads_A1_V"], 5), 9)
old_A = [math.log10(r["I0_V"] / max(v, 1e-6)) for v in old]
fig, ax = plt.subplots(figsize=(7, 4.5), dpi=150)
ax.plot(tr["t"], raw_A, color="#c8c8c8", lw=0.8, label="raw")
ax.plot(tr["t"], old_A, color="#e39b7b", lw=1.2, label="old filter (0.1 s median + 0.25 s mean)")
ax.plot(tr["t"], r["A"], color=COL["OA"], lw=2.2, label="new: bubble spikes cut out + 0.5 s mean")
ax.axhline(0, color="k", lw=0.6)
ax.set_ylim(min(r["A"]) - 0.05, max(r["A"]) * 1.4)
ax.set_xlabel("Time (s)")
ax.set_ylabel("Absorbance in the OA cell")
ax.legend(fontsize=8, loc="lower left")
ax.set_title(f"Bubble removal: {r['bubble_fraction']:.0%} of samples bridged", fontsize=11)
fig.tight_layout()
fig.savefig(HERE / "filtering_before_after.png")

# ---- 4. ICA cell: every trial with light, with the detection threshold ----
lit = [t for t in trials if usable(t["ICA"])]
cols = 4
rows = math.ceil(len(lit) / cols)
fig, axs = plt.subplots(rows, cols, figsize=(14, 3 * rows), dpi=120, squeeze=False)
for ax, tr in zip(axs.ravel(), lit):
    r = tr["ICA"]
    ax.plot(tr["t"], r["A"], color="#c8c8c8", lw=0.8)
    ax.plot(tr["t"], r["A_detect"], color=COL[tr["aim"]], lw=2)
    ax.axhline(r["threshold_A"], color="#b03a2e", ls="--", lw=1)
    ax.axhline(0, color="k", lw=0.5)
    if r["detected"]:
        ax.axvspan(tr["t"][r["start_index"]], tr["t"][r["end_index"]], color="#f6d7a7", alpha=0.6)
    ax.set_title(f"aimed {tr['aim']}, {tr['time'][:2]}:{tr['time'][2:]}  "
                 f"{'DETECTED' if r['detected'] else 'not detected'}"
                 f"{'  (low gain)' if r['gain_mode'] == 'low' else ''}", fontsize=9)
    ax.set_ylim(min(-0.02, min(r["A_detect"]) * 1.2), max(r["threshold_A"], max(r["A_detect"])) * 1.4)
for ax in axs.ravel()[len(lit):]:
    ax.axis("off")
fig.suptitle("ICA cell absorbance (1.5 s mean) and detection threshold (3σ of the baseline)", fontsize=12)
fig.tight_layout()
fig.savefig(HERE / "ica_detection.png")

# ---- table ----
with open(HERE / "injection_summary.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["file", "aim", "injected_mL", "OA_I0_V", "OA_peak_A", "OA_detected", "OA_bubbles",
                "ICA_I0_V", "ICA_peak_A", "ICA_threshold_A", "ICA_detected", "ICA_gain_mode"])
    for tr in trials:
        o, c = tr["OA"], tr["ICA"]
        w.writerow([tr["file"], tr["aim"], tr["inj"], f"{o['I0_V']:.3f}", f"{peak(o):.4f}", int(o["detected"]),
                    f"{o['bubble_fraction']:.2f}", f"{c['I0_V']:.3f}", f"{peak(c):.4f}",
                    f"{c['threshold_A']:.4f}", int(c["detected"]), c["gain_mode"]])
print(f"LOO {correct}/{len(trials)}, threshold {thr_all:.4f}")
for tr in lit:
    print(tr["aim"], tr["time"], "ICA detected" if tr["ICA"]["detected"] else "ICA missed")


# ---- 5. decision-level fusion of the two optical cells (leave-one-out) ----
CLASSES = ["ICA", "Both", "OA"]


def fused(i, oa_thr):
    """Combine the two cells' yes/no evidence. A cell with no light is left out (gating).
    Dye has to go somewhere, so if the OA cell saw none, it went to the ICA."""
    tr = trials[i]
    oa_yes = peak(tr["OA"]) > oa_thr
    ica_ok = usable(tr["ICA"])
    if not oa_yes:
        return "ICA"
    if ica_ok and tr["ICA"]["detected"]:
        return "Both"
    return "OA"


def oa_only(i, oa_thr):
    return "Both" if peak(trials[i]["OA"]) > oa_thr else "ICA"  # best it can do: can't see the ICA


def ica_only(i, _thr):
    tr = trials[i]
    if not usable(tr["ICA"]):
        return "Both"  # no information: guess the commonest class
    return "Both" if tr["ICA"]["detected"] else "OA"  # can't see the OA


def loo_thr(i):
    ica = [y for j, (y, l) in enumerate(zip(ys, labels)) if j != i and l]
    other = [y for j, (y, l) in enumerate(zip(ys, labels)) if j != i and not l]
    return math.sqrt(max(ica) * min(other))


methods = {"OA cell only": oa_only, "ICA cell only": ica_only, "Fused (both cells + gating)": fused}
fig, axs = plt.subplots(1, 3, figsize=(13, 4.3), dpi=150)
scores = {}
for ax, (name, fn) in zip(axs, methods.items()):
    m = [[0] * 3 for _ in CLASSES]
    for i, tr in enumerate(trials):
        m[CLASSES.index(tr["aim"])][CLASSES.index(fn(i, loo_thr(i)))] += 1
    acc = sum(m[k][k] for k in range(3))
    scores[name] = acc
    ax.imshow(m, cmap="Blues", vmin=0, vmax=5)
    for r in range(3):
        for c in range(3):
            ax.text(c, r, m[r][c], ha="center", va="center", fontsize=13,
                    color="white" if m[r][c] >= 3 else "black")
    ax.set_xticks(range(3), CLASSES)
    ax.set_yticks(range(3), CLASSES)
    ax.set_xlabel("Predicted")
    ax.set_ylabel("Catheter aimed at")
    ax.set_title(f"{name}\n{acc} / {len(trials)} correct", fontsize=11)
fig.suptitle("Where did the dye go? Three classes, leave-one-out", fontsize=12)
fig.tight_layout()
fig.savefig(HERE / "fusion_confusion.png")
print("3-class:", scores)

# ---- 6. redundancy: inlet Hall vs OA + ICA pressure flows ----
pts = []
for tr in trials:
    t, inp = tr["t"], tr["inp"]
    b = [i for i in range(len(t)) if t[i] < 5]
    hz = (inp["hall_pulses"][b[-1]] - inp["hall_pulses"][0]) / (t[b[-1]] - t[0])
    q = sum(statistics.fmean(tr[c]["flow_series"][i] for i in b) for c in ("OA", "ICA"))
    pts.append((hz, q, tr["time"] < "2100", tr))
train = [(h, q) for h, q, s1, _ in pts if s1]
k = sum(h * q for h, q in train) / sum(h * h for h, _ in train)  # Q = k x Hall rate
sd = statistics.stdev([q - k * h for h, q in train])
fig, ax = plt.subplots(figsize=(7, 4.8), dpi=150)
hs = [0, max(h for h, *_ in pts) * 1.1]
ax.plot(hs, [k * h for h in hs], color="k", lw=1.5, label=f"fit on session 1: Q = {k:.2f} x Hall rate")
ax.fill_between(hs, [k * h - 3 * sd for h in hs], [k * h + 3 * sd for h in hs], color="#ccc", alpha=0.5,
                label="±3σ: sensors agree")
for h, q, s1, tr in pts:
    bad = abs(q - k * h) > 3 * sd
    ax.scatter(h, q, s=70, color="#2a9d4b" if not bad else "#b03a2e", marker="o" if s1 else "s",
               edgecolor="k", zorder=3)
ax.scatter([], [], color="#2a9d4b", edgecolor="k", label="consistent")
ax.scatter([], [], color="#b03a2e", edgecolor="k", label="flagged: flows don't add up")
ax.scatter([], [], color="w", edgecolor="k", marker="s", label="session 2 (test)")
ax.set_xlabel("Inlet Hall sensor (pulses/s)")
ax.set_ylabel("OA + ICA flow from the pressure sensors (mL/min)")
ax.set_title("Redundant flow sensors check each other (mass balance)", fontsize=11)
ax.legend(fontsize=8, loc="upper left")
ax.set_xlim(left=0)
ax.set_ylim(bottom=0)
fig.tight_layout()
fig.savefig(HERE / "flow_mass_balance.png")
flagged = [tr["time"] for h, q, s1, tr in pts if abs(q - k * h) > 3 * sd]
print(f"Hall K: {k:.3f} mL/min per pulse/s ({60 / k:.1f} pulses/mL), sd {sd:.1f}; flagged {flagged}")
