"""Workflow from photodiode voltage to dye concentration, drawn left to right (no equations;
those are in Section 6.1). Writes results/fig_optical_workflow.png.
    python results/fig_optical_workflow.py"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = Path(__file__).resolve().parent
plt.rcParams["font.family"] = "Arial"
BOX, EDGE, ORANGE = "#cfe2f3", "#333333", "#ff9900"

boxes = ["Photodiode\noutput voltage\n(V)", "Light\nintensity\n(I)", "Absorbance\n(A)", "Concentration\n(c)"]
steps = ["Linear\nsensor gain", "Log ratio to\nclear water", "Beer–Lambert\n+ stray light"]
W, H, GAP = 2.2, 1.3, 1.75
fig, ax = plt.subplots(figsize=(10.5, 2.9))
xs = [i * (W + GAP) for i in range(len(boxes))]
for x, txt in zip(xs, boxes):
    ax.add_patch(FancyBboxPatch((x, 0), W, H, boxstyle="round,pad=0,rounding_size=0.18",
                                fc=BOX, ec=EDGE, lw=1.2))
    ax.text(x + W / 2, H / 2, txt, ha="center", va="center", fontsize=13)
for x, txt in zip(xs, steps):
    ax.add_patch(FancyArrowPatch((x + W, H / 2), (x + W + GAP, H / 2), arrowstyle="-|>",
                                 mutation_scale=14, color=EDGE, lw=1.2))
    ax.text(x + W + GAP / 2, H / 2 + 0.12, txt, ha="center", va="bottom", fontsize=10.5)
# dilution series calibration: absorbance -> concentration, drawn underneath
xa, xc, y = xs[2] + W / 2, xs[3] + W / 2, -0.55
ax.plot([xa, xa, xc], [0, y, y], color=ORANGE, lw=2.5, solid_joinstyle="miter")
ax.add_patch(FancyArrowPatch((xc, y), (xc, 0), arrowstyle="-|>", mutation_scale=18, color=ORANGE, lw=2.5))
ax.text((xa + xc) / 2, y - 0.1, "Dilution series calibration", ha="center", va="top",
        fontsize=13, color=ORANGE, fontweight="bold")
ax.set_xlim(-0.1, xs[-1] + W + 0.1)
ax.set_ylim(-1.15, H + 0.1)
ax.set_aspect("equal")
ax.axis("off")
fig.savefig(HERE / "fig_optical_workflow.png", dpi=200, bbox_inches="tight", facecolor="white")
print("wrote results/fig_optical_workflow.png")
