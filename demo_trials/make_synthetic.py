"""Synthetic broken-ICA trial for the demo: the real 22:38 injection (aimed at both branches, large
ICA reflux, POOR), with the ICA cell's signal scaled to 2%, as in low-gain mode (the OPT101's
1 MOhm feedback resistor not connected; real low-gain baselines were 10-35 mV). Every other
column is the real recording. Load it in demo_gui.py as a trainee trial: it must come out
UNVERIFIED, not GOOD.
    python demo_trials/make_synthetic.py"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "trainee_aimed-both_reflux_2238.csv"
OUT = HERE / "SYNTHETIC_trainee_aimed-both_ICA-cell-dark.csv"
SCALE = 0.02

rows = list(csv.DictReader(open(SRC, newline="")))
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys())
    w.writeheader()
    for r in rows:
        r = dict(r)
        r["ads_A0_V"] = f"{float(r['ads_A0_V']) * SCALE:.5f}"   # ADS A0 = ICA cell
        w.writerow(r)
print(f"wrote {OUT.name}")
