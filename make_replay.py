"""Build a replay file for demo_gui.py from real 1 Dec injections:
  a 25 s quiet lead-in, the 22:36 injection aimed at the OA (use it as the expert's benchmark),
  a 20 s quiet gap, then the 22:38 injection aimed at both branches (large ICA reflux: a poor one).
The quiet stretches repeat each trial's own pre-injection baseline, so you have time to press
"Set from next injection" before the first dye arrives. Hall pulses are made continuous.
Writes replay/demo_replay_good_then_bad.csv.
    python make_replay.py
Then in demo_gui.py: "Replay a recording..." and pick that file."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "injection_data"
GOOD = DATA / "A1_inject_0.25mLdye_aim-OA_20261201-223640.csv"
BAD = DATA / "A1_inject_0.25mLdye_aim-Both_20261201-223815.csv"
OUT = HERE / "replay" / "demo_replay_good_then_bad.csv"
COLS = ["ads_A0_V", "ads_A1_V", "ads_A2_V", "ads_A3_V", "hall_pulses", "tank_temp_C"]
BASE_S = 5.0


def read(path):
    rows = list(csv.DictReader(open(path, newline="")))
    t = [float(r["time_s"]) for r in rows]
    vals = [[float(r[c]) for c in COLS] for r in rows]
    zero_oa = float(rows[0]["pressure_zero_V"]) if rows[0].get("pressure_zero_V") else None
    zero_ica = float(rows[0]["ica_pressure_zero_V"]) if rows[0].get("ica_pressure_zero_V") else None
    return t, vals, zero_oa, zero_ica


def quiet(t, vals, seconds):
    """`seconds` of the trial's own pre-injection baseline, repeated."""
    n = sum(1 for x in t if x < BASE_S)
    dt = (t[n - 1] - t[0]) / (n - 1)
    out = []
    while len(out) * dt < seconds:
        out += vals[:n]
    return [dt] * len(out), out


segments = []
g_t, g_v, z_oa, z_ica = read(GOOD)
b_t, b_v, _, _ = read(BAD)
for t, v, lead in ((g_t, g_v, 25.0), (b_t, b_v, 20.0)):
    dts, qv = quiet(t, v, lead)
    segments.append((dts, qv))
    segments.append(([t[0]] + [b - a for a, b in zip(t, t[1:])], v))

OUT.parent.mkdir(exist_ok=True)
with open(OUT, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["time_s"] + COLS + ["pressure_zero_V", "ica_pressure_zero_V"])
    t_now, hall, prev_raw = 0.0, 0.0, None
    first = True
    for dts, vals in segments:
        prev_raw = None
        for dt, v in zip(dts, vals):
            t_now += dt
            raw = v[4]
            if prev_raw is not None and raw >= prev_raw:
                hall += raw - prev_raw          # continuous pulse count across segments
            prev_raw = raw
            row = [f"{t_now:.5f}"] + [f"{x:.5f}" for x in v[:4]] + [f"{hall:.0f}", f"{v[5]:.3f}"]
            row += [f"{z_oa:.5f}", f"{z_ica:.5f}"] if first else ["", ""]
            first = False
            w.writerow(row)
print(f"wrote {OUT.relative_to(HERE)}: {t_now:.0f} s. Dye arrives at about {25 + 8:.0f} s and "
      f"{25 + 60 + 20 + 8:.0f} s: press 'Expert injection' at about {25 + 2:.0f} s and "
      f"'Trainee injection' at about {25 + 60 + 20 + 2:.0f} s.")
