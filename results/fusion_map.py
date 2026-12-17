"""Sensor fusion map in the same block style as signal_chain.py: sensors -> features ->
health monitoring checks / injection assessment rules -> verdict.
    python results/fusion_map.py
Writes results/fusion_map.png."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = Path(__file__).resolve().parent

SENSOR = "#d6e6f5"
FEAT = "#fff1b8"
RULE = "#e7dcf0"
OUT = "#d9efe0"
BAD = "#f6d5cf"
UNV = "#e4e4e4"
INK = "#222222"
GREY = "#555555"

fig, ax = plt.subplots(figsize=(13, 6.9))
ax.set_xlim(0, 13)
ax.set_ylim(-0.25, 6.65)
ax.axis("off")


def box(x, y, w, h, text, colour, size=8.5, weight="normal"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                fc=colour, ec=INK, lw=0.9, zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, weight=weight,
            linespacing=1.25, zorder=3)


def arrow(x0, y0, x1, y1, label=None, dy=0.06, dashed=False, size=7.5):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), zorder=1,
                arrowprops=dict(arrowstyle="-|>", lw=1.0, color=INK, ls="--" if dashed else "-",
                                shrinkA=0, shrinkB=0))
    if label:
        ax.text((x0 + x1) / 2, (y0 + y1) / 2 + dy, label, ha="center", va="bottom", fontsize=size)


# columns
SX, SW = 0.15, 2.2        # sensors
FX, FW = 2.85, 2.9        # features
CX, CW = 6.25, 2.75       # checks / rules
DX, DW = 9.5, 2.15        # decision
VX, VW = 11.95, 0.95      # verdict
H = 0.56

for x, w, t in [(SX, SW, "Sensors"), (FX, FW, "Features (per injection)"),
                (CX, CW, "Checks"), (DX, DW, "Decision"), (VX, VW, "Verdict")]:
    ax.text(x + w / 2, 6.45, t, ha="center", va="center", fontsize=9.5, weight="bold")
    ax.plot([x, x + w], [6.22, 6.22], color=INK, lw=0.6)

# two subtrees as shaded bands behind the feature and check columns
r1, r2, r3, r4 = 5.35, 4.65, 3.95, 3.25           # health monitoring rows
r5, r6, r7 = 2.0, 1.3, 0.42                     # injection assessment rows + benchmark
for y0, y1, name in [(r4 - 0.42, r1 + 0.62, "Health monitoring"),
                     (r7 - 0.36, r5 + 0.62, "Injection assessment")]:
    ax.add_patch(Rectangle((FX - 0.15, y0), CX + CW + 0.15 - (FX - 0.15), y1 - y0,
                           fc="#f4f4f4", ec="#bbbbbb", lw=0.6, zorder=0))
    ax.text(FX - 0.08, y1 - 0.05, name, ha="left", va="top", fontsize=8.5, weight="bold",
            color=GREY, zorder=3)

# sensors
box(SX, r1 - H / 2, SW, H, "DS18B20\ntank thermometer", SENSOR)
box(SX, r2 - H / 2, SW, H, "MPXV7002DP × 2\nOA and ICA branch ΔP", SENSOR)
cy0, cy1 = r6 - H / 2, r3 + H / 2
box(SX, cy0, SW, cy1 - cy0, "OPT101 × 2\nOA and ICA\noptical dye cells\n\nfiltered, converted\nto dye concentration\n(calibration, Sec. 6)",
    SENSOR)

# health monitoring features and checks
feats = [
    (r1, "Branch flows (1 s mean), corrected\nfor viscosity with tank temperature"),
    (r2, "Pump ripple on each branch\n(SD of raw ΔP over 5 s)"),
    (r3, "Cell baseline level and SD\n(5 s before the injection)"),
    (r4, "Bubble fraction on each cell\n(macrobubbles, either direction)"),
    (r5, "OA concentration area\n(5 s before to 10 s after bolus)"),
    (r6, "ICA concentration area\n(same window, drift removed)"),
]
checks = [
    (r2, "Both branches primed?\nripple > 40 mV"),
    (r3, "Each cell usable?\nnot dead, not in no-gain mode"),
    (r4, "Bubbles ≤ 5 % of samples?"),
    (r5, "Dye reached the OA?\nOA area > 0.59 × expert's"),
    (r6, "Reflux within limit?\nICA area ≤ expert's"),
]
for y, t in feats:
    box(FX, y - H / 2, FW, H, t, FEAT, size=8)
    arrow(FX + FW, y, CX, y, dashed=(y == r1))
box(CX, r1 - H / 2, CW, H, "Recorded only;\nnot used in the verdict", UNV, size=8)
for y, t in checks:
    box(CX, y - H / 2, CW, H, t, RULE, size=8)

# sensor -> feature arrows
arrow(SX + SW, r1, FX, r1)
arrow(SX + SW, r2 + 0.12, FX, r1 - 0.12)          # ΔP also feeds the flows
arrow(SX + SW, r2, FX, r2)
for y in (r3, r4, r5, r6):
    arrow(SX + SW, y, FX, y)

# expert benchmark sets the thresholds
box(FX, r7 - 0.25, FW, 0.5, "Expert benchmark injection,\nrecorded on the same setup each session", OUT, size=8)
arrow(FX + FW, r7, CX + CW / 2, r7, None)
ax.annotate("", xy=(CX + CW / 2, r6 - H / 2), xytext=(CX + CW / 2, r7), zorder=1,
            arrowprops=dict(arrowstyle="-|>", lw=1.0, color=INK, shrinkA=0, shrinkB=0))
ax.text(CX + CW / 2 + 0.06, (r7 + r6 - H / 2) / 2 - 0.04, "sets thresholds", ha="left",
        va="center", fontsize=7.5)

# decision box
dy0, dy1 = r6 - H / 2, r2 + H / 2
box(DX, dy0, DW, dy1 - dy0,
    "Rules, in order:\n\n"
    "1. OA cell unusable,\nbubbles or not primed\n→ Unverified\n\n"
    "2. Dye missed the OA\n→ Fail\n\n"
    "3. ICA cell unusable\n→ Unverified\n\n"
    "4. Reflux above limit\n→ Fail\n\n"
    "5. Otherwise → Pass",
    RULE, size=8)
for y in (r2, r3, r4, r5, r6):
    arrow(CX + CW, y, DX, y)


# verdicts
vh = 0.7
for y, t, c in [(4.2, "Pass", OUT), (3.0, "Fail", BAD), (1.8, "Unverified", UNV)]:
    box(VX, y - vh / 2, VW, vh, t, c, size=9, weight="bold")
    arrow(DX + DW, y, VX, y)

ax.text(6.5, -0.22, "The two optical cells are complementary (each sees one branch); the thermometer is "
        "cooperative with the ΔP sensors (viscosity correction). Dashed: recorded, not used in the verdict.",
        ha="center", va="bottom", fontsize=8, color=GREY)

fig.tight_layout()
out = HERE / "fusion_map.png"
fig.savefig(out, dpi=200)
print("wrote", out.relative_to(HERE.parent))
