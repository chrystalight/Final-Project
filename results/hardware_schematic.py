"""Block schematic of the acquisition hardware: sensors -> ADS1115 (I2C) -> Arduino Mega -> USB.
    python results/hardware_schematic.py
Writes results/hardware_schematic.png."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, Rectangle

HERE = Path(__file__).resolve().parent
FILL = "#e8e8e8"
K = "black"
LW = 1.3

fig, ax = plt.subplots(figsize=(15, 9.8))
ax.set_xlim(0, 15)
ax.set_ylim(0, 9.8)
ax.set_aspect("equal")
ax.axis("off")


def block(x, y, w, h, title, sub="", ty=None):
    ax.add_patch(Rectangle((x, y), w, h, fc=FILL, ec=K, lw=1.6))
    ty = y + h / 2 + (0.25 if sub else 0) if ty is None else ty
    ax.text(x + w / 2, ty, title, ha="center", va="center", fontsize=15)
    if sub:
        ax.text(x + w / 2, ty - 0.32, sub, ha="center", va="top", fontsize=9.5, linespacing=1.35)


def wire(*pts):
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color=K, lw=LW, solid_capstyle="round")


def term(x, y, label=None, side="left", size=10):
    ax.add_patch(Circle((x, y), 0.07, fc="white", ec=K, lw=LW, zorder=5))
    if label:
        dx = {"left": -0.14, "right": 0.14, "up": 0, "down": 0}[side]
        dy = {"left": 0, "right": 0, "up": 0.2, "down": -0.22}[side]
        ha = {"left": "right", "right": "left", "up": "center", "down": "center"}[side]
        ax.text(x + dx, y + dy, label, ha=ha, va="center", fontsize=size)


def dot(x, y):
    ax.add_patch(Circle((x, y), 0.05, fc=K, ec=K, zorder=5))


def pin(x, y, name, side, ha=None):
    """Pin name written just inside a block edge."""
    off = {"left": 0.1, "right": -0.1, "top": 0, "bottom": 0}[side]
    va = {"left": "center", "right": "center", "top": "top", "bottom": "bottom"}[side]
    ha = ha or {"left": "left", "right": "right", "top": "center", "bottom": "center"}[side]
    ax.text(x + off, y - (0.1 if side == "top" else 0), name, ha=ha, va=va, fontsize=10)


def resistor(x0, y0, x1, y1, label, n=6, amp=0.09, lab_side=1, lab_off=0.28):
    """Zigzag between two points (horizontal or vertical)."""
    import numpy as np
    L = ((x1 - x0) ** 2 + (y1 - y0) ** 2) ** 0.5
    ux, uy = (x1 - x0) / L, (y1 - y0) / L
    px, py = -uy, ux
    lead = 0.25 * L
    pts = [(x0, y0), (x0 + ux * lead, y0 + uy * lead)]
    zz = L - 2 * lead
    for i in range(1, 2 * n):
        s = lead + zz * i / (2 * n)
        a = amp * (1 if i % 2 else -1)
        pts.append((x0 + ux * s + px * a, y0 + uy * s + py * a))
    pts += [(x1 - ux * lead, y1 - uy * lead), (x1, y1)]
    wire(*pts)
    mx, my = (x0 + x1) / 2, (y0 + y1) / 2
    ax.text(mx + px * lab_off * lab_side, my + py * lab_off * lab_side, label, ha="center", va="center", fontsize=9.5)


def ground(x, y):
    wire((x, y), (x, y - 0.12))
    for i, w in enumerate((0.18, 0.12, 0.06)):
        wire((x - w, y - 0.12 - i * 0.06), (x + w, y - 0.12 - i * 0.06))


def led(x, y):
    """Downward LED at (x, y) top terminal; returns bottom y."""
    h = 0.3
    ax.add_patch(Polygon([(x - 0.15, y), (x + 0.15, y), (x, y - h)], closed=True, fc="white", ec=K, lw=LW))
    wire((x - 0.15, y - h), (x + 0.15, y - h))
    for k in (0, 0.13):
        ax.annotate("", xy=(x + 0.5, y - 0.02 - k), xytext=(x + 0.2, y - 0.12 - k),
                    arrowprops=dict(arrowstyle="-|>", lw=1, color=K, mutation_scale=9))
    return y - h


# ---------------------------------------------------------------- sensors (left)
SX, SW, SH = 2.2, 2.6, 1.3
sensors = [  # (y bottom, title, sub, ADS input, net)
    (7.6, "OPT101", "ICA optical cell\n1 MΩ internal feedback (pins 4–5)", "AIN0", "ICA_cell"),
    (5.75, "OPT101", "OA optical cell\n1 MΩ internal feedback (pins 4–5)", "AIN1", "OA_cell"),
    (3.9, "MPXV7002DP", "OA branch ΔP\n2.5 V at 0 Pa", "AIN2", "OA_dP"),
    (2.05, "MPXV7002DP", "ICA branch ΔP\n2.5 V at 0 Pa", "AIN3", "ICA_dP"),
]
AX, AY, AW, AH = 6.0, 1.7, 3.0, 7.3
for i, (y, title, sub, ain, net) in enumerate(sensors):
    block(SX, y, SW, SH, title, sub)
    for x, lab, nt in ((SX + 0.6, "V+", "5V"), (SX + 2.0, "GND", "GND")):
        wire((x, y + SH), (x, y + SH + 0.22))
        term(x, y + SH + 0.22, nt, side="right", size=9)
        pin(x, y + SH, lab, "top")
    yo = y + SH / 2
    pin(SX + SW, yo, "OUT" if i < 2 else "VOUT", "right")
    wire((SX + SW, yo), (AX, yo))
    pin(AX, yo, ain, "left")
    ax.text((SX + SW + AX) / 2, yo + 0.12, net, ha="center", va="bottom", fontsize=9.5)

# LED drive for the optical cells (left of each OPT101)
for (y, *_), dpin in zip(sensors[:2], ("D8", "D9")):
    lx = 1.25
    top = y + SH - 0.02
    term(lx, top, f"Mega {dpin}", side="up", size=9)
    resistor(lx, top, lx, top - 0.5, "R", n=4, amp=0.07, lab_side=-1)
    bot = led(lx, top - 0.5)
    ax.text(lx - 0.25, top - 0.68, "red\nLED", ha="right", va="center", fontsize=8.5, color="#444")
    wire((lx, bot), (lx, y + 0.3))
    ground(lx, y + 0.3)
ax.text(1.65, 9.25, "light through\nthe dye cell", ha="left", va="center", fontsize=8.5, color="#444")

for y, *_ in sensors[2:]:
    ax.text(SX - 0.12, y + SH / 2, "P1, P2 ports\nacross the\nprinted bore", ha="right", va="center",
            fontsize=8.5, color="#444")

# ---------------------------------------------------------------- ADS1115 (middle)
block(AX, AY, AW, AH, "ADS1115 ADC",
      "16-bit ΔΣ, 4-input MUX + PGA\n250 SPS, single-shot\nI²C address 0x48 (ADDR → GND)\n\n"
      "AIN0, AIN1: ±4.096 V (125 µV/bit)\nAIN2, AIN3: ±6.144 V (187.5 µV/bit)", ty=AY + AH - 0.62)
for x, lab, net in ((AX + 0.6, "VDD", "5V"), (AX + 1.5, "GND", "GND"), (AX + 2.4, "ADDR", "GND")):
    wire((x, AY + AH), (x, AY + AH + 0.3))
    term(x, AY + AH + 0.3, net, side="up", size=10)
    pin(x, AY + AH, lab, "top")
I2C = {"SCL": 5.6, "SDA": 5.0}
for name, y in I2C.items():
    pin(AX + AW, y, name, "right")
pin(AX + AW, 3.6, "ALERT (n.c.)", "right")

# ---------------------------------------------------------------- Arduino Mega (right)
MX, MY, MW, MH = 11.0, 0.9, 2.6, 8.1
block(MX, MY, MW, MH, "Arduino Mega 2560", "calibration_logger.ino\nI²C master, 100 kHz\n1-Wire master",
      ty=MY + MH - 0.9)
for name, y, mpin in (("SCL", I2C["SCL"], "21 / SCL"), ("SDA", I2C["SDA"], "20 / SDA")):
    wire((AX + AW, y), (MX, y))
    pin(MX, y, mpin, "left")
    ax.text((AX + AW + MX) / 2, y + 0.12, name, ha="center", va="bottom", fontsize=10)
for x, lab, net in ((MX + 0.7, "5V", "5V"), (MX + 1.9, "GND", "GND")):
    wire((x, MY + MH), (x, MY + MH + 0.3))
    term(x, MY + MH + 0.3, net, side="up", size=10)
    pin(x, MY + MH, lab, "top")
for y, d in ((5.6, "D8"), (5.0, "D9")):
    pin(MX + MW, y, d, "right")
    wire((MX + MW, y), (MX + MW + 0.45, y))
    term(MX + MW + 0.45, y, "to LED", side="right", size=9)
pin(MX + MW, 3.4, "USB", "right")
wire((MX + MW, 3.4), (MX + MW + 0.45, 3.4))
term(MX + MW + 0.45, 3.4, "Laptop\n115200 baud\n5 V supply", side="right", size=9)

# ---------------------------------------------------------------- DS18B20 + pull-up
TX, TY, TW, TH = 6.0, 0.2, 3.0, 1.1
block(TX, TY, TW, TH, "DS18B20", "tank temperature, 12-bit", ty=TY + TH / 2 + 0.2)
DQ_Y = 0.75
pin(TX + TW, DQ_Y, "DQ", "right")
wire((TX + TW, DQ_Y), (MX, DQ_Y))
dot(9.95, DQ_Y)
resistor(9.95, DQ_Y, 9.95, 1.6, "4.7 kΩ", n=4, amp=0.07, lab_off=0.5)
term(9.95, 1.6, "5V", side="up", size=10)
pin(MX, DQ_Y, "39", "left")
ax.text(10.5, DQ_Y + 0.12, "1-Wire", ha="center", va="bottom", fontsize=10)
for yy, lab in ((1.0, "VDD"), (0.5, "GND")):
    pin(TX, yy, lab, "left")
    wire((TX, yy), (TX - 0.35, yy))
    term(TX - 0.35, yy, "5V" if lab == "VDD" else "GND", side="left", size=10)

fig.tight_layout()
out = HERE / "hardware_schematic.png"
fig.savefig(out, dpi=200)
print("wrote", out.name)
