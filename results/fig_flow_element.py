"""Schematic of the 3D-printed laminar flow element: a straight bore with a hose barb on each end
and two pressure-tap barbs 25 mm apart, piped to the two ports of the MPXV7002DP.
Not to scale. Writes results/fig_flow_element.png.
    python results/fig_flow_element.py"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

HERE = Path(__file__).resolve().parent
plt.rcParams["font.family"] = "Arial"
BODY, EDGE, FLUID, TUBE, SENSOR = "#d9d9d9", "#333333", "#9fc5e8", "#7f7f7f", "#4d4d4d"

fig, ax = plt.subplots(figsize=(8, 4.6))
x0, x1, h, r = 0, 60, 6, 1.2          # body from x0 to x1, half-height h, bore half-height r
taps = (17.5, 42.5)                   # 25 mm apart

# body and end barbs (barbs drawn as a tapered spigot with one ridge)
ax.add_patch(Rectangle((x0, -h), x1 - x0, 2 * h, fc=BODY, ec=EDGE, lw=1.2, zorder=2))
for s in (-1, 1):
    xe = x0 if s < 0 else x1
    pts = [(xe, -3.2), (xe + s * 7, -3.2), (xe + s * 7, -3.8), (xe + s * 11, -2.4),
           (xe + s * 11, 2.4), (xe + s * 7, 3.8), (xe + s * 7, 3.2), (xe, 3.2)]
    ax.add_patch(Polygon(pts, closed=True, fc=BODY, ec=EDGE, lw=1.2, zorder=2))
# bore through everything
ax.add_patch(Rectangle((x0 - 11, -r), x1 - x0 + 22, 2 * r, fc=FLUID, ec=EDGE, lw=0.8, zorder=3))

# pressure-tap barbs on top, with their small channels down to the bore
for i, xt in enumerate(taps):
    ax.add_patch(Polygon([(xt - 1.6, h), (xt - 1.6, h + 4), (xt - 2.2, h + 4), (xt - 1.2, h + 7),
                          (xt + 1.2, h + 7), (xt + 2.2, h + 4), (xt + 1.6, h + 4), (xt + 1.6, h)],
                         closed=True, fc=BODY, ec=EDGE, lw=1.2, zorder=2))
    ax.add_patch(Rectangle((xt - 0.5, r), 1.0, h + 7 - r, fc=FLUID, ec=EDGE, lw=0.6, zorder=3))
    ax.text(xt + (-2.6 if i == 0 else 2.6), h + 2.2, f"$P_{i + 1}$", ha="right" if i == 0 else "left",
            va="center", fontsize=12)

# tubing up to the sensor
ys = 27
sx, sw, sh = 19, 22, 6
ports = (sx + 5, sx + sw - 5)
for xt, xp in zip(taps, ports):
    ax.plot([xt, xt, xp, xp], [h + 7, h + 12, ys - 5, ys - sh / 2 + 0.2], color=TUBE, lw=4,
            solid_capstyle="butt", solid_joinstyle="round", zorder=1)
ax.add_patch(FancyBboxPatch((sx, ys - sh / 2), sw, sh, boxstyle="round,pad=0,rounding_size=0.8",
                            fc=SENSOR, ec=EDGE, lw=1.2, zorder=4))
ax.text(sx + sw / 2, ys, "MPXV7002DP", ha="center", va="center", color="white", fontsize=11, zorder=5)
ax.text(ports[0] - 1.2, ys - sh / 2 - 0.4, "+", ha="right", va="top", fontsize=12, zorder=5)
ax.text(ports[1] + 1.2, ys - sh / 2 - 0.4, "−", ha="left", va="top", fontsize=12, zorder=5)
ax.text(sx + sw + 1.5, ys, r"$\Delta P = P_1 - P_2$", ha="left", va="center", fontsize=12)

# dimensions
yd = -h - 3.5
ax.add_patch(FancyArrowPatch((taps[0], yd), (taps[1], yd), arrowstyle="<|-|>", mutation_scale=10,
                             color=EDGE, lw=1))
for xt in taps:
    ax.plot([xt, xt], [yd - 1, -h], color=EDGE, lw=0.6, ls=":")
ax.text(sum(taps) / 2, yd - 0.8, "L = 25 mm", ha="center", va="top", fontsize=11)
ax.annotate("Bore, D = 1.66 mm\n(as printed)", xy=(50, -0.8), xytext=(52, -14.5), fontsize=10.5,
            ha="left", va="center", arrowprops=dict(arrowstyle="-", color=EDGE, lw=0.8))
ax.text(x0 - 5.5, -5.6, "Hose barb", ha="right", va="top", fontsize=10)
ax.text(x1 + 5.5, -5.6, "Hose barb", ha="left", va="top", fontsize=10)

# flow
for xa in (x0 - 20, x1 + 13):
    ax.add_patch(FancyArrowPatch((xa, 0), (xa + 7, 0), arrowstyle="-|>", mutation_scale=16,
                                 color="#0072BD", lw=2))
ax.text(x0 - 16.5, 1.6, "Q", ha="center", va="bottom", fontsize=12, color="#0072BD", style="italic")

ax.set_xlim(-22, 88)
ax.set_ylim(-17, 32)
ax.set_aspect("equal")
ax.axis("off")
fig.savefig(HERE / "fig_flow_element.png", dpi=200, bbox_inches="tight", facecolor="white")
print("wrote results/fig_flow_element.png")
