import sys, glob, re, json
sys.path.insert(0, ".")
import injection_analysis as ia
cp = ia.default_calibration_paths(); fc = ia.load_flow_calibration(ia.default_flow_calibration_paths())
cal = {"A0": ia.load_calibration(cp, "A0"), "A1": ia.load_calibration(cp, "A1")}
rows = []
for f in sorted(glob.glob("injection_data/*aim-*[0-9].csv")):
    inp = ia.read_trace_inputs(f); t, _, _ = ia.read_trace(f); z = ia.read_trace_zero(f)
    iz = inp.get("ica_pressure_zero_V", [None])[0]
    m = re.search(r"inject_([\d.]+)mLdye_aim-(\w+)_(\d+-\d+)", f); inj, aim, stamp = float(m[1]), m[2], m[3]
    out = {"file": f.split("\\")[-1].split("/")[-1], "aim": aim, "inj": inj, "time": stamp[-6:-2]}
    for name, col, c, pcol, zz in (("OA", "ads_A1_V", "A1", "ads_A2_V", z), ("ICA", "ads_A0_V", "A0", "ads_A3_V", iz)):
        v = inp[col]
        try:
            r = ia.analyze(t, v, cal[c], inj, None, 0.05, 5, pressure_V=inp[pcol], flow_cal=fc, zero_V=zz, stock_fraction=1.0)
        except Exception as e:
            out[name] = {"err": str(e)}; continue
        out[name] = {"I0": r["I0_V"], "sA": r["sigma_base_A"], "det": r["detected"], "peak": r.get("peak_fraction"),
                     "int": r.get("integral"), "dye": r.get("dye_mL"), "flow": r.get("mean_flow_mL_min") or (sum(r["flow_series"])/len(r["flow_series"]) if "flow_series" in r else None),
                     "peakA": max(r["A"]), "thr": r["threshold_A"]}
    rows.append(out)
json.dump(rows, open(sys.argv[1], "w"), indent=1)
for o in rows:
    s = f"{o['time']} {o['aim']:4s} {o['inj']:.2f}  "
    for k in ("OA", "ICA"):
        d = o[k]
        if "err" in d: s += f"| {k} ERR {d['err'][:40]} "; continue
        s += f"| {k} I0 {d['I0']:.3f} sA {d['sA']:.4f} pkA {d['peakA']:.3f}/thr {d['thr']:.3f} det {int(d['det'])} int {d['int'] or 0:.3f} Q {d['flow'] or 0:.1f} dye {d['dye'] or 0:.3f} "
    print(s)
