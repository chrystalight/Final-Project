"""Experiment: force the two branch pressure flows to satisfy Q_OA + Q_ICA = Q_in (inlet Hall),
then score "did dye reach the OA?" with dye volume = Q_OA x integral of c dt (leave-one-out).
Result on the 22 small-catheter trials (2 Dec): peak A 22/22, integral 20/22, raw-flow volume 18/22,
forced-flow volume 17-18/22. Hall vs Q_OA + Q_ICA correlate at only r = 0.24, so forcing them
to agree moves error from one sensor to the other rather than removing it.
Run: python results/mass_balance_test.py"""
import glob, math, re, statistics, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import injection_analysis as ia

cp = ia.default_calibration_paths()
fc = ia.load_flow_calibration(ia.default_flow_calibration_paths())
CAL = {"A0": ia.load_calibration(cp, "A0"), "A1": ia.load_calibration(cp, "A1")}
CELLS = {"OA": ("ads_A1_V", "A1", "ads_A2_V"), "ICA": ("ads_A0_V", "A0", "ads_A3_V")}

def load(f):
    inp = ia.read_trace_inputs(f)
    t, _, _ = ia.read_trace(f)
    m = re.search(r"inject_([\d.]+)mLdye_aim-(\w+)_(\d+)-(\d+)", f)
    zeros = {"OA": ia.read_trace_zero(f), "ICA": inp.get("ica_pressure_zero_V", [None])[0]}
    res = {}
    for cell, (col, c, pcol) in CELLS.items():
        res[cell] = ia.analyze(t, inp[col], CAL[c], float(m[1]), None, 0.05, 5,
                               pressure_V=inp[pcol], flow_cal=fc, zero_V=zeros[cell])
    return {"aim": m[2], "inj": float(m[1]), "time": m[4][:4], "t": t, "inp": inp,
            "zeros": zeros, **res}

trials = [load(f) for f in sorted(glob.glob(str(ROOT / "injection_data" / "*aim-*[0-9].csv")))]
trials = [t for t in trials if t["time"] < "2250"]

def hall_rate(tr, win=1.0):
    t, h = tr["t"], tr["inp"]["hall_pulses"]
    out, j0, j1 = [], 0, 0
    for i, ti in enumerate(t):
        while t[j0] < ti - win / 2: j0 += 1
        while j1 + 1 < len(t) and t[j1 + 1] <= ti + win / 2: j1 += 1
        dt = t[j1] - t[j0]
        out.append((h[j1] - h[j0]) / dt if dt > 0 else float("nan"))
    # fill edges
    return out

for tr in trials:
    tr["hr"] = hall_rate(tr)
    b = [i for i, x in enumerate(tr["t"]) if x < 5]
    tr["h0"] = statistics.fmean(tr["hr"][i] for i in b if math.isfinite(tr["hr"][i]))
    tr["qoa0"] = statistics.fmean(tr["OA"]["flow_series"][i] for i in b)
    tr["qica0"] = statistics.fmean(tr["ICA"]["flow_series"][i] for i in b)

# K: Hall pulses/s per mL/min, fit through the origin on all baselines (robust: median ratio)
ratios = [tr["h0"] / (tr["qoa0"] + tr["qica0"]) for tr in trials if tr["qoa0"] + tr["qica0"] > 20]
K = statistics.median(ratios)
print(f"K = {K:.3f} pulses/s per mL/min  ({K*60:.0f} pulses/mL), from {len(ratios)} trials")
print(f"{'time':5} {'aim':4} {'hall':>6} {'Qin':>6} {'Qoa':>6} {'Qica':>6} {'resid':>6} | {'Qoa*':>6} {'Qica*':>6} zOA zICA")
SIG_P, SIG_H = fc.s, 0.01  # pressure flow scatter (mL/min); Hall relative

def reconcile(qoa, qica, qin):
    """Weighted least-squares projection onto Q_OA + Q_ICA = Q_in."""
    v = [SIG_P ** 2, SIG_P ** 2, (SIG_H * max(qin, 1)) ** 2]
    r = qin - qoa - qica
    s = sum(v)
    return qoa + r * v[0] / s, qica + r * v[1] / s, qin - r * v[2] / s

for tr in trials:
    qin = [h / K if math.isfinite(h) else float("nan") for h in tr["hr"]]
    oa, ica = tr["OA"]["flow_series"], tr["ICA"]["flow_series"]
    rec = [reconcile(a, b, c) if math.isfinite(c) else (a, b, c) for a, b, c in zip(oa, ica, qin)]
    tr["qoa_r"] = [x[0] for x in rec]
    tr["qica_r"] = [x[1] for x in rec]
    tr["qin"] = qin
    q0 = tr["h0"] / K
    a, b, _ = reconcile(tr["qoa0"], tr["qica0"], q0)
    print(f"{tr['time']:5} {tr['aim']:4} {tr['h0']:6.1f} {q0:6.1f} {tr['qoa0']:6.1f} {tr['qica0']:6.1f} "
          f"{q0 - tr['qoa0'] - tr['qica0']:6.1f} | {a:6.1f} {b:6.1f} {tr['zeros']['OA']} {tr['zeros']['ICA']}")


def dye(tr, cell, q):
    r = tr[cell]
    if not r.get("detected"):
        return 0.0
    s, e, c, t = r["start_index"], r["end_index"], r["fraction"], tr["t"]
    vol = sum(0.5 * (q[i] * c[i] + q[i + 1] * c[i + 1]) / 60 * (t[i + 1] - t[i]) for i in range(s, e))
    if r.get("tail_tau_s"):
        vol += q[e] / 60 * r["tail_c"] * r["tail_tau_s"]
    return vol


def forced(tr, mode):
    """Q_OA after forcing the balance. equal: residual split evenly (equal pressure-sensor noise);
    prop: Q_in shared in the measured OA:ICA ratio. A trial whose Hall reads 0 keeps its raw flow."""
    oa, ica, qin = tr["OA"]["flow_series"], tr["ICA"]["flow_series"], tr["qin"]
    if tr["h0"] < 5:
        return oa
    out = []
    for a, b, c in zip(oa, ica, qin):
        if not math.isfinite(c):
            out.append(a)
        elif mode == "equal":
            out.append(a + (c - a - b) / 2)
        else:
            out.append(c * max(a, 0) / max(max(a, 0) + max(b, 0), 1e-6))
    return out


def best_thr(xs, ls):
    cand = sorted(set(xs))
    mids = [(a + b) / 2 for a, b in zip(cand, cand[1:])] + [cand[0] - 1, cand[-1] + 1]
    err = lambda th: sum((x > th) == l for x, l in zip(xs, ls))
    m = min(err(th) for th in mids)
    good = sorted(th for th in mids if err(th) == m)
    return good[len(good) // 2]


lab = [tr["aim"] == "ICA" for tr in trials]  # True: no dye should reach the OA
feats = {
    "peak A": [max(tr["OA"]["A"][tr["OA"]["baseline_end"] + 1:]) for tr in trials],
    "integral c dt": [dye(tr, "OA", [60.0] * len(tr["t"])) for tr in trials],
    "Q_raw x integral": [dye(tr, "OA", tr["OA"]["flow_series"]) for tr in trials],
    "Q_forced (equal) x integral": [dye(tr, "OA", forced(tr, "equal")) for tr in trials],
    "Q_forced (prop) x integral": [dye(tr, "OA", forced(tr, "prop")) for tr in trials],
}
print()
for name, xs in feats.items():
    wrong = [f"{trials[i]['time']} {trials[i]['aim']}" for i in range(len(trials))
             if (xs[i] > best_thr(xs[:i] + xs[i + 1:], lab[:i] + lab[i + 1:])) == lab[i]]
    print(f"{name:30} LOO {len(trials) - len(wrong)}/{len(trials)}  wrong: {wrong}")
ok = [tr for tr in trials if tr["h0"] > 5]
print("corr(Hall rate, Q_OA + Q_ICA) =",
      round(statistics.correlation([t["h0"] for t in ok], [t["qoa0"] + t["qica0"] for t in ok]), 2))
