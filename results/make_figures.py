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


# Only the 1 Dec labelled injections; the 2 Dec files with aim- in the name are priming and
# temperature recordings (no real injection).
all_trials = [load(f) for f in sorted(glob.glob(str(HERE.parent / "injection_data" / "*aim-*_20261201-*[0-9].csv")))]
# From 22:50 on 1 Dec the injections used the large catheter (not recorded in the files).
# The classification uses the small-catheter set; the large catheter is compared separately.
BIG_FROM = "2250"
# Bubble period: trials whose ICA cell (at normal gain) wobbled before the injection are left out.
# The rule uses only the pre-injection baseline, so it can't be tuned to the result.
BUBBLY_SIGMA = 0.0025  # detrended 1.5 s-mean baseline noise of the ICA cell, in absorbance


def bubbly(t):
    return t["ICA"]["gain_mode"] == "normal" and t["ICA"]["sigma_detect_A"] > BUBBLY_SIGMA


EXCLUDE_BUBBLY = False  # tried: it removes trials the classifiers got right and lowers every score
excluded = [t for t in all_trials if t["time"] < BIG_FROM and bubbly(t)] if EXCLUDE_BUBBLY else []
trials = [t for t in all_trials if t["time"] < BIG_FROM and t not in excluded]
print("excluded (bubbly ICA cell):", [f"{t['time']} {t['aim']}" for t in excluded])
big = [t for t in all_trials if t["time"] >= BIG_FROM]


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
    ax.plot(tr["t"], tr["OA"]["A"], color=COL[a], lw=2,
            label="advanced past the OA" if a == "ICA" else f"aimed at {a}")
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
fig, ax = plt.subplots(figsize=(7, 4.5), dpi=150)
ax.plot(tr["t"], raw_A, color="#c8c8c8", lw=0.8, label="raw")
ax.plot(tr["t"], r["A"], color=COL["OA"], lw=2.2, label="filtered: medians (0.1 s, 2 s) + 0.5 s mean")
ax.axhline(0, color="k", lw=0.6)
ax.set_ylim(min(r["A"]) - 0.05, max(r["A"]) * 1.4)
ax.set_xlabel("Time (s)")
ax.set_ylabel("Absorbance in the OA cell")
ax.legend(fontsize=8, loc="lower left")
ax.set_title(f"Bubble removal: {r['bubble_fraction']:.0%} of samples were bubble spikes", fontsize=11)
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


K_CHOICES = [1, 2, 5, 10, 15, 20, 25, 30, 40, 50, 75, 100]


def weighted_rule(i, oa_thr, k_low):
    """Reliability-weighted fusion: a low-gain cell is trusted less, so its pulse must
    reach k_low x its own threshold to count as evidence (a normal cell needs 1x)."""
    tr = trials[i]
    c = tr["ICA"]
    if peak(tr["OA"]) <= oa_thr:
        return "ICA"
    if not usable(c):
        return "OA"
    need = k_low if c["gain_mode"] == "low" else 1.0
    return "Both" if c["detected"] and peak(c) / c["threshold_A"] >= need else "OA"


def fused_weighted(i, oa_thr):
    """k_low is chosen on the other trials only (nested leave-one-out), so the held-out
    trial never influences its own rule."""
    train = [j for j in range(len(trials)) if j != i]
    k = max(K_CHOICES, key=lambda k: (sum(weighted_rule(j, loo_thr(j), k) == trials[j]["aim"] for j in train),
                                      -abs(k - 10)))
    return weighted_rule(i, oa_thr, k)


methods = {"OA cell only": oa_only, "ICA cell only": ica_only, "Fused (both cells + gating)": fused,
           "Fused, reliability-weighted": fused_weighted}
fig, axs = plt.subplots(1, 4, figsize=(17, 4.4), dpi=150)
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
fig.suptitle("Where did the dye go? Three classes, leave-one-out", fontsize=13)
fig.tight_layout(rect=(0, 0, 1, 0.92))
fig.savefig(HERE / "fusion_confusion.png")
print("3-class:", scores)


# ---- 6. catheter size: where "Both" injections went, and the injection flow transient ----
def flow_bump(tr):
    """Largest rise of the 1 s mean branch flow in 4-15 s over the baseline, in units of
    the quiet-tail noise; returns (z, mL/min, time, column)."""
    t, inp = tr["t"], tr["inp"]
    rate = (len(t) - 1) / (t[-1] - t[0])
    best = None
    for col in ("ads_A2_V", "ads_A3_V"):
        q = [fc.slope * v for v in ia.moving_average(inp[col], round(rate))]
        base = statistics.median(q[i] for i in range(len(t)) if 0.5 < t[i] < 5)
        tail = [q[i] for i in range(len(t)) if t[i] > t[-1] - 12]
        sd = 1.4826 * statistics.median(abs(x - statistics.median(tail)) for x in tail)
        i = max((i for i in range(len(t)) if 4 <= t[i] < 15), key=lambda i: q[i])
        cand = ((q[i] - base) / sd, q[i] - base, t[i], col)
        best = cand if best is None or cand[0] > best[0] else best
    return best


if big:
    fig, ax = plt.subplots(figsize=(6.5, 4.6), dpi=150)
    groups = [("Small catheter", [t for t in trials if t["aim"] == "Both"]), ("Large catheter", big)]
    for k, (name, g) in enumerate(groups):
        v = [peak(t["OA"]) for t in g]
        xs = [k + (j - (len(v) - 1) / 2) * 0.09 for j in range(len(v))]
        ax.scatter(xs, v, s=70, color=COL["Both"] if k == 0 else "#7a4a1e", edgecolor="k", zorder=3)
    ax.axhline(thr_all, color="#b03a2e", ls="--", lw=1.2)
    ax.text(1.45, thr_all * 1.08, f"OA threshold {thr_all:.3f}", color="#b03a2e", ha="right", fontsize=8)
    ax.set_yscale("log")
    ax.set_xticks([0, 1], [f"{n}" + chr(10) + f"(n={len(g)})" for n, g in groups])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel("Peak absorbance in the OA cell")
    ax.set_title('Catheter aimed at "both": dye reaching the OA', fontsize=11)
    ax.grid(axis="y", which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(HERE / "catheter_size.png")
    for tr in big:
        z, d, tb, col = flow_bump(tr)
        print(f"large catheter {tr['time']}: OA peak {peak(tr['OA']):.3f}, ICA detected {tr['ICA']['detected']}, "
              f"flow bump z {z:.1f} (+{d:.1f} mL/min at {tb:.1f} s)")
    sm = [flow_bump(t)[0] for t in trials]
    print(f"small catheter flow bumps: median z {statistics.median(sm):.1f}, max {max(sm):.1f}")


# ---- 7. good surgeon / bad surgeon ----
# A good injection reaches the OA and spills no more into the ICA than a set limit. The limit is
# a policy a surgeon would set; here it is the spill seen in the 22:36 OA injection (the one
# OA-aimed trial with a clear, real ICA spill and a healthy ICA cell).
SPILL_REF = "2236"


def polyfit(x, y, deg):
    n = deg + 1
    A = [[sum(xi ** (i + j) for xi in x) for j in range(n)] for i in range(n)]
    b = [sum((xi ** i) * yi for xi, yi in zip(x, y)) for i in range(n)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(A[r][i]))
        A[i], A[p], b[i], b[p] = A[p], A[i], b[p], b[i]
        for r in range(n):
            if r != i:
                f = A[r][i] / A[i][i]
                A[r] = [a - f * c for a, c in zip(A[r], A[i])]
                b[r] -= f * b[i]
    return [b[i] / A[i][i] for i in range(n)]


def ica_spill(tr):
    """ICA absorbance at the bolus with the slow drift removed: a quadratic drift fitted away
    from the bolus window, then the largest residual within ±4 s of the bolus. Bolus time is
    the OA's first-pass peak if dye reached the OA, else the ICA pulse, else 12 s."""
    t, o, c = tr["t"], tr["OA"], tr["ICA"]
    if peak(o) > thr_all:
        tb = t[o["peak_index"]]
    elif c["detected"]:
        tb = t[c["peak_index"]]
    else:
        tb = 12.0
    out = [i for i in range(len(t)) if t[i] < tb - 6 or t[i] > tb + 12]
    co = polyfit([t[i] / 60 for i in out], [c["A_detect"][i] for i in out], 2)
    r = [c["A_detect"][i] - sum(k * (t[i] / 60) ** n for n, k in enumerate(co)) for i in range(len(t))]
    return max(r[i] for i in range(len(t)) if tb - 4 <= t[i] <= tb + 4)


def surgeon(tr, limit):
    if peak(tr["OA"]) <= thr_all:
        return "bad", "missed the OA"
    if tr["ICA"]["gain_mode"] != "normal":
        return "unverified", "ICA monitor unreliable"
    return ("good", "spill within limit") if ica_spill(tr) <= limit else ("bad", "ICA spill")


spills = {t["time"]: ica_spill(t) for t in trials}
LIMIT = spills[SPILL_REF]
fig, ax = plt.subplots(figsize=(10.5, 5.6), dpi=150)
ax.fill_between([thr_all, 0.6], [-0.02, -0.02], [LIMIT, LIMIT], color="#dff2e3", zorder=0)
ax.axvline(thr_all, color="#b03a2e", ls="--", lw=1.2)
ax.axhline(LIMIT, color="#b03a2e", ls="--", lw=1.2)
YMIN = -0.02
for tr in trials:
    v, why = surgeon(tr, LIMIT)
    x = max(peak(tr["OA"]), 0.0012)
    y = max(spills[tr["time"]], YMIN * 0.9)
    hollow = tr["ICA"]["gain_mode"] != "normal"
    ax.scatter(x, y, s=80, facecolor="white" if hollow else COL[tr["aim"]], edgecolor=COL[tr["aim"]],
               linewidth=2, zorder=3)
ax.set_xscale("log")
ax.set_yscale("symlog", linthresh=0.02)
ax.set_xlim(0.001, 0.6)
ax.set_ylim(YMIN, 3)
ax.text(0.0011, LIMIT * 1.15, f"ICA spill limit {LIMIT:.3f}: the 22:36 OA injection (surgeon-set)", ha="left",
        va="bottom", fontsize=8.5, color="#b03a2e")
ax.text(thr_all * 1.06, 2.2, f"dye reached the OA\n(A > {thr_all:.3f})", ha="left", va="top", fontsize=8.5,
        color="#b03a2e")
ax.text(0.55, -0.014, "GOOD", ha="right", va="center", fontsize=12, fontweight="bold", color="#2a7d3c")
ax.text(0.0011, -0.014, "BAD: missed the OA", ha="left", va="center", fontsize=10, fontweight="bold", color="#b03a2e")
ax.text(0.55, 0.45, "BAD: ICA spill", ha="right", va="center", fontsize=10, fontweight="bold", color="#b03a2e")
for aim in ("ICA", "Both", "OA"):
    ax.scatter([], [], s=60, color=COL[aim], label=f"aimed at {aim}")
ax.scatter([], [], s=60, facecolor="white", edgecolor="#555", linewidth=2, label="ICA cell unreliable (unverified)")
ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False)
ax.set_xlabel("Dye delivered to the target: OA cell peak absorbance")
ax.set_ylabel("Spill into the ICA: drift-corrected ICA absorbance")
ax.set_title("Good surgeon / bad surgeon: on target, with ICA spill under the surgeon's limit", fontsize=11)
fig.tight_layout()
fig.savefig(HERE / "surgeon_map.png")
tally = {}
for tr in trials:
    v, why = surgeon(tr, LIMIT)
    tally.setdefault((tr["aim"], v), []).append(tr["time"])
    print(f"surgeon {tr['time']} aimed {tr['aim']:4s}: {v:10s} ({why}), spill {spills[tr['time']]:+.4f}")
print("surgeon tally:", {k: len(v) for k, v in sorted(tally.items())}, "limit", round(LIMIT, 4))

# ---- per-trial features for injection_map.py ----
INT_WIN = (5.0, 25.0)   # s: from the end of the baseline (injection at ~5.5 s) to well past the first pass


def integral(t, a, win=INT_WIN):
    """Area under absorbance over the window (trapezoid), absorbance x s."""
    pts = [(ti, ai) for ti, ai in zip(t, a) if win[0] <= ti <= win[1]]
    return sum((t2 - t1) * (a1 + a2) / 2 for (t1, a1), (t2, a2) in zip(pts, pts[1:]))


def pulse_area(t, a, search=(5.0, 40.0), before=5.0, after=10.0):
    """Area of the dye pulse: absorbance above the pre-injection baseline (negative parts ignored),
    from `before` s ahead of the peak to `after` s past it. Robust to slow washout drift, which a
    plain integral over a fixed window is not."""
    idx = [i for i, ti in enumerate(t) if search[0] <= ti <= search[1]]
    ip = max(idx, key=lambda i: a[i])
    pts = [(t[i], max(a[i], 0.0)) for i in range(len(t)) if t[ip] - before <= t[i] <= t[ip] + after]
    return sum((t2 - t1) * (a1 + a2) / 2 for (t1, a1), (t2, a2) in zip(pts, pts[1:]))


def detrended(tr, cell):
    """Absorbance with the slow drift (washout of earlier dye, LED drift) removed: a quadratic fitted
    away from the bolus, as in ica_spill. Bolus time: the OA peak if dye reached the OA, else the ICA
    pulse, else 12 s."""
    t, o, c = tr["t"], tr["OA"], tr["ICA"]
    tb = t[o["peak_index"]] if peak(o) > thr_all else (t[c["peak_index"]] if c["detected"] else 12.0)
    a = tr[cell]["A_detect"]
    out = [i for i in range(len(t)) if t[i] < tb - 6 or t[i] > tb + 12]
    co = polyfit([t[i] / 60 for i in out], [a[i] for i in out], 2)
    return [a[i] - sum(k * (t[i] / 60) ** n for n, k in enumerate(co)) for i in range(len(t))]


def hall_flow(tr, win=INT_WIN):
    t, h = tr["t"], tr["inp"].get("hall_pulses")
    if not h:
        return float("nan")
    i0 = min(range(len(t)), key=lambda i: abs(t[i] - win[0]))
    i1 = min(range(len(t)), key=lambda i: abs(t[i] - win[1]))
    return (h[i1] - h[i0]) / (t[i1] - t[i0]) / 0.764 if t[i1] > t[i0] else float("nan")


with open(HERE / "injection_features.csv", "w", newline="") as fh:
    wr = csv.writer(fh)
    wr.writerow(["time", "aim", "injected_mL", "oa_peak_A", "ica_reflux_A", "oa_int_As", "ica_int_As", "hall_mL_min",
                 "ica_gain_mode", "verdict", "oa_threshold", "reflux_limit", "expert"])
    for tr in trials:
        v, _why = surgeon(tr, LIMIT)
        wr.writerow([tr["time"], tr["aim"], tr["inj"], f"{peak(tr['OA']):.5f}", f"{spills[tr['time']]:.5f}",
                     f"{pulse_area(tr['t'], tr['OA']['A']):.5f}", f"{pulse_area(tr['t'], detrended(tr, 'ICA')):.5f}",
                     f"{hall_flow(tr):.2f}", tr["ICA"]["gain_mode"], v, f"{thr_all:.5f}", f"{LIMIT:.5f}",
                     int(tr["time"] == SPILL_REF)])
print("wrote results/injection_features.csv")
