"""Data acquisition signal chain (L2 p3 style): sensors -> ADS1115 -> Arduino Mega -> USB serial
-> laptop (injection_gui.py) -> CSV -> offline analysis.
    python results/signal_chain.py
Writes results/signal_chain.png."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent

SENSOR = "#d6e6f5"
ADC = "#fff1b8"
MCU = "#e7dcf0"
PC = "#d9efe0"
INK = "#222222"

fig, ax = plt.subplots(figsize=(13, 5.6))
ax.set_xlim(0, 13)
ax.set_ylim(0, 5.6)
ax.axis("off")


def box(x, y, w, h, text, colour, size=9, weight="normal"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                fc=colour, ec=INK, lw=0.9))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, weight=weight,
            linespacing=1.25)


def arrow(x0, y0, x1, y1, label=None, dy=0.09, dashed=False, size=7.5):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", lw=1.0, color=INK, ls="--" if dashed else "-",
                                shrinkA=0, shrinkB=0))
    if label:
        ax.text((x0 + x1) / 2, (y0 + y1) / 2 + dy, label, ha="center", va="bottom", fontsize=size)


# stage headers (L2 p3)
stages = [(0.15, 2.6, "Sensing + on-chip\nconditioning"), (3.25, 1.6, "Digitization"),
          (5.35, 1.9, "Sampling + timestamps"), (7.55, 1.3, "Transmission"),
          (9.05, 1.8, "Recording"), (11.1, 1.75, "Offline processing")]
for x, w, t in stages:
    ax.text(x + w / 2, 5.3, t, ha="center", va="center", fontsize=9.5, weight="bold")
    ax.plot([x, x + w], [5.02, 5.02], color=INK, lw=0.6)

# sensors: (row y, name, conditioning, destination)
rows = [
    (4.25, "OPT101  ·  ICA optical cell", "photodiode + transimpedance amp"),
    (3.55, "OPT101  ·  OA optical cell", "photodiode + transimpedance amp"),
    (2.85, "MPXV7002DP  ·  OA ΔP", "piezoresistive, amplified, 2.5 V at 0 Pa"),
    (2.15, "MPXV7002DP  ·  ICA ΔP", "piezoresistive, amplified, 2.5 V at 0 Pa"),
    (1.35, "Hall flow sensor  ·  inlet", "open-collector pulses, pull-up"),
    (0.55, "DS18B20  ·  tank temperature", "digital, 12-bit, 0.0625 °C steps"),
]
SW, SH = 2.6, 0.58
for y, name, cond in rows:
    box(0.15, y - SH / 2, SW, SH, f"{name}\n{cond}", SENSOR, size=8)

# ADS1115 spans the four analog rows
ads_y0, ads_y1 = 2.15 - SH / 2, 4.25 + SH / 2
box(3.25, ads_y0, 1.6, ads_y1 - ads_y0,
    "ADS1115\n16-bit ΔΣ ADC\nI²C 0x48\n250 SPS\n\ncells: ±4.096 V\n(125 µV/bit)\nΔP: ±6.144 V\n(188 µV/bit)",
    ADC, size=8.5)
for y, ch in zip((4.25, 3.55, 2.85, 2.15), ("A0", "A1", "A2", "A3")):
    arrow(0.15 + SW, y, 3.25, y, ch, size=8)

# Arduino Mega spans all rows
mega_y0, mega_y1 = 0.55 - SH / 2, 4.25 + SH / 2
box(5.35, mega_y0, 1.9, mega_y1 - mega_y0,
    "Arduino Mega 2560\ncalibration_logger v5\n\n\"M\" command:\nreads A0→A3 in turn,\nthen Hall count\nand latest °C\n\none line per pass\nt = micros()\n≈ 37 Hz (27 ms)",
    MCU, size=8.5)
arrow(4.85, 3.2, 5.35, 3.2, "I²C", size=8)
arrow(0.15 + SW, 1.35, 5.35, 1.35, "pin 2 interrupt (falling-edge count)", size=8)
arrow(0.15 + SW, 0.55, 5.35, 0.55, "pin 39 1-Wire (new value every 0.76 s)", size=8)

# serial link: data out, command back
arrow(7.25, 2.95, 9.05, 2.95, "USB serial\n115200 baud\nt_us,A0,A1,A2,A3,\npulses,°C", dy=0.08, size=7.5)
arrow(9.05, 2.15, 7.25, 2.15, "M 30000 0 1 2 3 99 98", dy=-0.27, dashed=True, size=7.5)

# laptop
box(9.05, 1.4, 1.8, 2.5,
    "Laptop\ninjection_gui.py\n\nzero pressure (pump off)\nrecord 30 or 60 s\nlive plots\n\nsaves trace CSV\n+ _processed.csv\n+ injection_log",
    PC, size=8.5)
arrow(10.85, 2.65, 11.1, 2.65)
box(11.1, 1.4, 1.75, 2.5,
    "injection_analysis.py\nresults/*.py\n\nfilters\nabsorbance\nflow\nfeatures\nverdict",
    PC, size=8.5)

ax.text(6.5, 0.0, "Fixed wiring: ADS A0 = ICA cell, A1 = OA cell, A2 = OA ΔP, A3 = ICA ΔP.  "
        "Dashed arrow: the laptop's command to the board.", ha="center", va="bottom", fontsize=8,
        color="#555555")

fig.tight_layout()
out = HERE / "signal_chain.png"
fig.savefig(out, dpi=200)
print("wrote", out.relative_to(HERE.parent))
