"""Calibration logger for the OPT101 optical cells.

Pairs with calibration_logger/calibration_logger.ino. Enter the ADS1115
channel (A0, A1, or both at once) and the volumes of water and dye in the
sample, press Record, and the Arduino streams the voltage for the trial
duration, plotted live as it arrives (one panel per channel).

Monitor streams A0 and A1 continuously and plots the last few seconds,
without saving anything (handy for checking the cells and lining things up).
For troubleshooting it can instead read one of the Mega's own analog pins
directly (no ADS1115, no I2C), so you can wire a sensor straight to the board.

A trial with 0 mL of dye sets that channel's I0 (you can also type I0 in).
Every dye trial after that gets an absorbance A = log10(I0 / I) and is added
to a calibration plot of absorbance against dye fraction, dye / (water + dye),
with a least-squares line, R^2, adjusted R^2 and standard error S.

Each channel of a trial is saved to its own CSV (channel and volumes in the
filename) and appended to opt101_calibration_summary.csv as its own row.

Requires: pip install pyserial
"""

import csv
import math
import queue
import re
import statistics
import threading
import time
import tkinter as tk
from bisect import bisect_left
from collections import deque
from datetime import datetime
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import serial
import serial.tools.list_ports

BAUD = 115200
CHANNELS = {"A0": 0, "A1": 1}  # label -> ADS1115 input
BOTH = "A0 + A1"                # channel choice that records every channel at once
DEFAULT_DATA_DIR = Path(__file__).resolve().parent / "calibration_data"
SUMMARY_STEM = "opt101_calibration_summary"
SUMMARY_FIELDS = [
    "recorded_at", "channel", "water_mL", "dye_mL", "dye_fraction",
    "mean_V", "std_V", "n_samples", "sample_rate_Hz", "I0_V", "absorbance", "file",
]
# Columns a summary needs for Load session (older summaries without I0_V/absorbance
# still load: absorbance is recomputed from the 0 mL dye trials in the file).
REQUIRED_COLUMNS = {"channel", "water_mL", "dye_mL", "mean_V", "std_V"}
EXCLUSIONS_NAME = "excluded_trials.txt"  # trial CSVs left out of the fit, one per line
MONITOR_WINDOW_S = 10.0  # seconds of history the monitor plot shows
MONITOR_CHUNK_MS = 1000  # the monitor asks the Arduino for back-to-back chunks this long
ADS_SOURCE = "ADS1115 A0 + A1"
MEGA_PINS = 16           # Mega analog pins A0-A15
MONITOR_SOURCES = [ADS_SOURCE] + [f"Mega pin A{i} (direct)" for i in range(MEGA_PINS)]


ARDUINO_VIDS = {0x2341, 0x2A03, 0x1A86, 0x10C4}  # Arduino, Arduino.org, CH340 clones, CP210x
ARDUINO_WORDS = ("arduino", "ch340", "ch341", "usb serial", "usb-serial", "cp210")


def serial_port_choices():
    """Port labels like "COM5  (Arduino Mega 2560)", likely Arduinos first.
    Returns (labels, index of the best guess or None)."""
    ports = serial.tools.list_ports.comports()

    def looks_like_arduino(p):
        return p.vid in ARDUINO_VIDS or any(w in (p.description or "").lower() for w in ARDUINO_WORDS)

    ports = sorted(ports, key=lambda p: (not looks_like_arduino(p), p.device))
    labels = [f"{p.device}  ({p.description})" if p.description and p.description != p.device
              else p.device for p in ports]
    best = 0 if ports and looks_like_arduino(ports[0]) else None
    return labels, best


def port_device(label):
    """The device name ("COM5") from a port label."""
    return label.split()[0] if label.strip() else ""


def no_response_message(port, booted):
    """Explain a connection that opened but never got READY."""
    if booted:
        return ("The Arduino started but never finished starting up. It's probably stuck "
                "talking to the ADS1115: check SDA/SCL (pins 20/21) and the ADS1115's power, "
                "or unplug SDA and SCL, press reset and connect again.")
    return (f"No response on {port}.\n\n"
            "- Is this the Arduino's port? It's the one under Tools > Port in the Arduino IDE.\n"
            "- Is calibration_logger.ino uploaded?\n"
            "- Are the Serial Monitor/Plotter and the other GUIs closed?\n\n"
            "If all of that is right, the board may be stuck on the I2C bus: unplug SDA and "
            "SCL (pins 20/21), press reset and connect again.")


def filename_part(text):
    """Make user text safe for a filename."""
    return re.sub(r"[^A-Za-z0-9.\-]", "", text.strip())


def parse_volume(text, name, allow_zero):
    """Parse a volume in mL, raising ValueError with a readable message."""
    try:
        value = float(text)
    except ValueError:
        raise ValueError(f"Enter the {name} volume as a number of mL.") from None
    if value < 0 or (value == 0 and not allow_zero):
        raise ValueError(f"The {name} volume must be {'0 or more' if allow_zero else 'more than 0'} mL.")
    return value


def summary_path(data_dir):
    """The summary CSV to append to. If an existing file has different columns
    (from an older version of this GUI), use a numbered file instead of mixing them."""
    for i in range(1, 100):
        path = data_dir / (f"{SUMMARY_STEM}.csv" if i == 1 else f"{SUMMARY_STEM}_{i}.csv")
        if not path.exists():
            return path
        with open(path, newline="") as f:
            if next(csv.reader(f), None) == SUMMARY_FIELDS:
                return path
    raise OSError("Too many summary files with old column layouts in the save folder.")


def linear_fit(xs, ys):
    """Least-squares line y = slope*x + intercept, with R^2, adjusted R^2 and S when n >= 3."""
    n = len(xs)
    if n < 2:
        return None
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        return None
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    intercept = my - slope * mx
    fit = {"n": n, "slope": slope, "intercept": intercept}
    if n >= 3:
        sse = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
        sst = sum((y - my) ** 2 for y in ys)
        r2 = 1 - sse / sst if sst > 0 else 1.0
        fit.update(r2=r2, adj_r2=1 - (1 - r2) * (n - 1) / (n - 2), S=math.sqrt(sse / (n - 2)))
    return fit


def absorbance_of(i0, mean, std):
    """A = log10(I0 / I) and its within-trial SD, sd_I / (I ln 10); (None, None) if undefined."""
    if not i0 or i0 <= 0 or mean <= 0:
        return None, None
    return math.log10(i0 / mean), std / (mean * math.log(10))


def make_trial(file, folder, recorded, channel, water, dye, mean, std, n, i0, excluded=()):
    """One trial as the GUI keeps it, whether just recorded or loaded from a summary."""
    a, sd_a = absorbance_of(i0, mean, std) if dye > 0 else (None, None)
    return {
        "file": file, "folder": folder, "recorded": recorded, "channel": channel,
        "water": water, "dye": dye, "fraction": dye / (water + dye),
        "mean": mean, "std": std, "n": n, "i0": i0, "A": a, "sdA": sd_a,
        "included": file not in excluded,
    }


def read_exclusions(folder):
    try:
        lines = (folder / EXCLUSIONS_NAME).read_text().splitlines()
    except FileNotFoundError:
        return set()
    return {line.strip() for line in lines if line.strip() and not line.startswith("#")}


def update_exclusion(folder, file, excluded):
    """Add or remove one trial from the folder's exclusions file."""
    names = read_exclusions(folder)
    if excluded:
        names.add(file)
    else:
        names.discard(file)
    (folder / EXCLUSIONS_NAME).write_text(
        "# Trials left out of the calibration fit (one trial CSV per line)\n"
        + "".join(f"{name}\n" for name in sorted(names)))


def read_session(path):
    """Load the trials in a summary CSV. Returns (trials, latest I0 per channel)."""
    folder = path.parent
    excluded = read_exclusions(folder)
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        columns = set(reader.fieldnames or [])
        missing = REQUIRED_COLUMNS - columns
        if missing:
            raise ValueError(f"{path.name} isn't an OPT101 calibration summary "
                             f"(missing columns: {', '.join(sorted(missing))}).")
        rows = list(reader)

    trials, latest_i0 = [], {}
    for row in rows:
        channel, dye, mean = row["channel"], float(row["dye_mL"]), float(row["mean_V"])
        if dye == 0:
            i0 = mean
        elif "I0_V" in columns:
            i0 = float(row["I0_V"]) if row["I0_V"] else None  # the I0 used when recorded
        else:
            i0 = latest_i0.get(channel)  # older summaries: most recent blank before it
        if i0:
            latest_i0[channel] = i0
        trials.append(make_trial(
            row.get("file", ""), folder, row.get("recorded_at", ""), channel,
            float(row["water_mL"]), dye, mean, float(row["std_V"]),
            int(row["n_samples"]) if row.get("n_samples") else 0, i0, excluded))
    return trials, latest_i0


def nice_ticks(lo, hi, target=5):
    """Round tick values covering lo..hi, and the decimals needed to label them."""
    raw = (hi - lo) / target
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 5, 10) if m * mag >= raw)
    decimals = max(0, -math.floor(math.log10(step)))
    first = math.ceil(lo / step) * step
    count = int((hi - first) / step + 1e-9) + 1
    return [first + i * step for i in range(count)], decimals


def draw_axes(c, xlo, xhi, ylo, yhi, xlabel, ylabel, margins=(70, 14, 12, 38)):
    """Draw a framed plot area with ticks and axis labels on canvas c.
    Returns (xmap, ymap) converting data values to canvas coordinates."""
    left, right, top, bottom = margins
    w, h = c.winfo_width(), c.winfo_height()
    x0, x1, y0, y1 = left, w - right, top, h - bottom  # y0 is the top edge
    c.create_rectangle(x0, y0, x1, y1, outline="#999")

    def xmap(x):
        return x0 + (x - xlo) / (xhi - xlo) * (x1 - x0)

    def ymap(y):
        return y1 - (y - ylo) / (yhi - ylo) * (y1 - y0)

    ticks, decimals = nice_ticks(xlo, xhi, 6)
    for x in ticks:
        c.create_line(xmap(x), y1, xmap(x), y1 + 4, fill="#666")
        c.create_text(xmap(x), y1 + 6, text=f"{x:.{decimals}f}", anchor="n", fill="#333")
    ticks, decimals = nice_ticks(ylo, yhi, 5)
    for y in ticks:
        c.create_line(x0, ymap(y), x1, ymap(y), fill="#eee")
        c.create_text(x0 - 6, ymap(y), text=f"{y:.{decimals}f}", anchor="e", fill="#333")
    c.create_text((x0 + x1) / 2, h - 2, text=xlabel, anchor="s", fill="#333")
    c.create_text(12, (y0 + y1) / 2, text=ylabel, angle=90, fill="#333")
    return xmap, ymap


class PlotCanvas(ttk.Frame):
    """A resizable white canvas that calls draw() whenever it needs repainting."""

    def __init__(self, parent, width, height):
        super().__init__(parent)
        self.canvas = tk.Canvas(self, width=width, height=height, bg="white", highlightthickness=0)
        self.canvas.pack(fill="both", expand=True)
        self.canvas.bind("<Configure>", lambda _e: self.draw())

    def ready(self):
        """Clear the canvas; return False if it is too small to draw on yet."""
        self.canvas.delete("all")
        return self.canvas.winfo_width() >= 120 and self.canvas.winfo_height() >= 100

    def message(self, text):
        c = self.canvas
        c.create_text(c.winfo_width() / 2, c.winfo_height() / 2, text=text, fill="#888",
                      width=c.winfo_width() - 40, justify="center")

    def draw(self):
        raise NotImplementedError


class LivePlot(PlotCanvas):
    """Voltage-vs-time plot, one stacked panel per channel, redrawn as samples arrive."""

    TRACE = {"A0": "#1f5fbf", "A1": "#7a3db8"}
    MEAN = "#d0661c"
    MIN_SPAN_V = 0.002  # never zoom in tighter than 2 mV

    def __init__(self, parent):
        self.times, self.traces, self.means = [], {}, {}
        self.duration = 10.0
        self.xlabel = "Time (s)"
        super().__init__(parent, width=520, height=300)

    def reset(self, duration, channels):
        self.times, self.duration, self.means = [], duration, {}
        self.traces = {ch: [] for ch in channels}
        self.draw()

    def set_data(self, times, traces, means=None):
        """traces: {channel: volts}, each the same length as times."""
        self.times, self.traces, self.means = times, traces, means or {}
        self.draw()

    def draw(self):
        if not self.ready():
            return
        if not self.times:
            self.message("Press Record to start a trial")
            return
        h = self.canvas.winfo_height()
        n = len(self.traces)
        for i, (ch, volts) in enumerate(self.traces.items()):
            if volts:
                last = i == n - 1
                margins = (70, 14, 12 + i * h / n, (38 if last else 30) + (n - 1 - i) * h / n)
                self.draw_panel(ch, self.times[:len(volts)], volts, margins, last)

    def draw_panel(self, ch, times, volts, margins, last):
        lo, hi = min(volts), max(volts)
        if hi - lo < self.MIN_SPAN_V:
            mid = (hi + lo) / 2
            lo, hi = mid - self.MIN_SPAN_V / 2, mid + self.MIN_SPAN_V / 2
        pad = (hi - lo) * 0.08
        xmap, ymap = draw_axes(self.canvas, 0, self.duration, lo - pad, hi + pad,
                               self.xlabel if last else "", f"{ch} voltage (V)", margins)
        colour = self.TRACE.get(ch, "#1f5fbf")

        # One min/max pair per pixel column, so spikes stay visible however many samples there are.
        points = []
        col = col_lo = col_hi = None
        for t, v in zip(times, volts):
            px = int(xmap(min(max(t, 0.0), self.duration)))
            if px != col:
                if col is not None:
                    points += [col, ymap(col_lo), col, ymap(col_hi)]
                col, col_lo, col_hi = px, v, v
            else:
                col_lo, col_hi = min(col_lo, v), max(col_hi, v)
        points += [col, ymap(col_lo), col, ymap(col_hi)]
        self.canvas.create_line(*points, fill=colour)

        mean = self.means.get(ch)
        if mean is not None:
            y = ymap(mean)
            x0, x1 = xmap(0), xmap(self.duration)
            self.canvas.create_line(x0, y, x1, y, fill=self.MEAN, dash=(5, 3), width=2)
            self.canvas.create_text(x1 - 4, y - 3, text=f"mean {mean:.5f} V",
                                    anchor="se", fill=self.MEAN)


class CalibrationPlot(PlotCanvas):
    """Absorbance against dye fraction, with +/-2 SD error bars and the fitted line.
    Excluded trials are drawn as hollow grey points and are not part of the fit."""

    POINT = "#1f5fbf"
    LATEST = "#d0661c"
    EXCLUDED = "#9a9a9a"
    FIT = "#2a9d4b"

    def __init__(self, parent):
        self.points, self.fit, self.latest = [], None, None
        super().__init__(parent, width=460, height=280)

    def set_data(self, points, fit, latest=None):
        self.points, self.fit, self.latest = points, fit, latest
        self.draw()

    def draw(self):
        if not self.ready():
            return
        if not self.points:
            self.message("Record a 0 mL dye trial (or type I₀) for this channel, "
                         "then record dye trials to build the calibration")
            return
        xs = [p["fraction"] for p in self.points]
        lows = [p["A"] - 2 * p["sdA"] for p in self.points]
        highs = [p["A"] + 2 * p["sdA"] for p in self.points]
        xhi = max(xs) * 1.1
        ylo, yhi = min(0.0, min(lows)), max(0.0, max(highs))
        if yhi - ylo < 0.01:
            yhi = ylo + 0.01
        pad = (yhi - ylo) * 0.08
        ylo, yhi = ylo - (pad if ylo < 0 else 0), yhi + pad
        c = self.canvas
        xmap, ymap = draw_axes(c, 0, xhi, ylo, yhi, "Dye fraction  dye / (water + dye)",
                               "Absorbance  log₁₀(I₀/I)")
        if ylo < 0:
            c.create_line(xmap(0), ymap(0), xmap(xhi), ymap(0), fill="#bbb")

        if self.fit:
            m, b = self.fit["slope"], self.fit["intercept"]
            c.create_line(xmap(0), ymap(b), xmap(xhi), ymap(m * xhi + b), fill=self.FIT, width=2)

        for p, lo, hi in zip(self.points, lows, highs):
            if not p["included"]:
                colour, fill = self.EXCLUDED, "white"
            else:
                colour = self.LATEST if p is self.latest else self.POINT
                fill = colour
            x, y = xmap(p["fraction"]), ymap(p["A"])
            c.create_line(x, ymap(lo), x, ymap(hi), fill=colour)
            c.create_line(x - 4, ymap(lo), x + 4, ymap(lo), fill=colour)
            c.create_line(x - 4, ymap(hi), x + 4, ymap(hi), fill=colour)
            c.create_oval(x - 4, y - 4, x + 4, y + 4, fill=fill, outline=colour if fill == "white" else "white")


class CalibrationApp:
    def __init__(self, root):
        self.root = root
        root.title("Optical Cell Calibration")
        self.ser = None
        self.events = queue.Queue()  # (kind, payload) from worker threads
        self.trial = None            # settings of the trial being recorded
        self.record_start = None
        self.live_times, self.live_volts = [], []
        self.plot_tick = 0
        self.monitoring = None       # monitor state while streaming (see toggle_monitor)
        self.trials = []             # every trial shown in the table (see make_trial)
        self.row_trial = {}          # table row id -> trial
        self._build_ui()
        self.refresh_ports()
        self.refresh_calibration()
        root.protocol("WM_DELETE_WINDOW", self.on_close)
        root.after(50, self.poll_events)

    # ---------- UI ----------

    def _build_ui(self):
        pad = {"padx": 6, "pady": 4}

        conn = ttk.LabelFrame(self.root, text="Arduino")
        conn.grid(row=0, column=0, sticky="ew", **pad)
        ttk.Label(conn, text="Port").grid(row=0, column=0, **pad)
        self.port_var = tk.StringVar()
        self.port_box = ttk.Combobox(conn, textvariable=self.port_var, width=28, state="readonly")
        self.port_box.grid(row=0, column=1, **pad)
        self.refresh_btn = ttk.Button(conn, text="Refresh", command=self.refresh_ports)
        self.refresh_btn.grid(row=0, column=2, **pad)
        self.connect_btn = ttk.Button(conn, text="Connect", command=self.toggle_connection)
        self.connect_btn.grid(row=0, column=3, **pad)
        self.conn_status = tk.StringVar(value="Not connected")
        ttk.Label(conn, textvariable=self.conn_status).grid(row=1, column=0, columnspan=4, sticky="w", **pad)

        trial = ttk.LabelFrame(self.root, text="Trial")
        trial.grid(row=1, column=0, sticky="ew", **pad)

        ttk.Label(trial, text="Channel").grid(row=0, column=0, sticky="w", **pad)
        self.channel_var = tk.StringVar(value="A0")
        ttk.Combobox(trial, textvariable=self.channel_var, values=list(CHANNELS) + [BOTH],
                     width=8, state="readonly").grid(row=0, column=1, sticky="w", **pad)
        self.cal_channel_var = tk.StringVar(value="A0")  # channel the calibration plot shows
        self.channel_var.trace_add("write", self.follow_channel)
        self.cal_channel_var.trace_add("write", lambda *_: self.refresh_calibration())

        ttk.Label(trial, text="Water (mL)").grid(row=1, column=0, sticky="w", **pad)
        self.water_var = tk.StringVar()
        ttk.Entry(trial, textvariable=self.water_var, width=12).grid(row=1, column=1, sticky="w", **pad)
        ttk.Label(trial, text="Dye (mL)").grid(row=1, column=2, sticky="w", **pad)
        self.dye_var = tk.StringVar(value="0")
        ttk.Entry(trial, textvariable=self.dye_var, width=10).grid(row=1, column=3, sticky="w", **pad)
        self.fraction_var = tk.StringVar()
        ttk.Label(trial, textvariable=self.fraction_var).grid(row=1, column=4, sticky="w", **pad)
        self.water_var.trace_add("write", self.update_fraction)
        self.dye_var.trace_add("write", self.update_fraction)

        ttk.Label(trial, text="I₀ (V)").grid(row=2, column=0, sticky="w", **pad)
        i0_row = ttk.Frame(trial)
        i0_row.grid(row=2, column=1, columnspan=4, sticky="w")
        self.i0_vars = {}
        for i, ch in enumerate(CHANNELS):
            ttk.Label(i0_row, text=ch).grid(row=0, column=2 * i, padx=(6 if i == 0 else 16, 4))
            self.i0_vars[ch] = tk.StringVar()
            ttk.Entry(i0_row, textvariable=self.i0_vars[ch], width=10).grid(row=0, column=2 * i + 1)
        ttk.Label(i0_row, text="set automatically by each 0 mL dye trial, or type a value",
                  foreground="#666").grid(row=0, column=2 * len(CHANNELS), padx=12)

        ttk.Label(trial, text="Duration (s)").grid(row=3, column=0, sticky="w", **pad)
        self.duration_var = tk.StringVar(value="10")
        ttk.Spinbox(trial, textvariable=self.duration_var, from_=1, to=60, increment=1,
                    width=8).grid(row=3, column=1, sticky="w", **pad)

        ttk.Label(trial, text="Save to").grid(row=4, column=0, sticky="w", **pad)
        self.dir_var = tk.StringVar(value=str(DEFAULT_DATA_DIR))
        ttk.Entry(trial, textvariable=self.dir_var, width=40).grid(row=4, column=1, columnspan=3, sticky="ew", **pad)
        ttk.Button(trial, text="Browse", command=self.choose_dir).grid(row=4, column=4, **pad)

        self.record_btn = ttk.Button(trial, text="Record", command=self.start_recording, state="disabled")
        self.record_btn.grid(row=5, column=0, **pad)
        self.monitor_btn = ttk.Button(trial, text="Monitor", command=self.toggle_monitor,
                                      state="disabled")
        self.monitor_btn.grid(row=5, column=1, sticky="w", **pad)
        self.source_var = tk.StringVar(value=ADS_SOURCE)
        self.source_box = ttk.Combobox(trial, textvariable=self.source_var, values=MONITOR_SOURCES,
                                       width=22, state="readonly")
        self.source_box.grid(row=5, column=2, columnspan=2, sticky="w", **pad)
        self.progress_var = tk.StringVar()
        ttk.Label(trial, textvariable=self.progress_var).grid(row=6, column=0, columnspan=5, sticky="w", **pad)

        plots = ttk.Frame(self.root)
        plots.grid(row=2, column=0, sticky="nsew")
        plots.columnconfigure(0, weight=1)
        plots.columnconfigure(1, weight=1)
        plots.rowconfigure(0, weight=1)

        live = ttk.LabelFrame(plots, text="Live trace")
        live.grid(row=0, column=0, sticky="nsew", **pad)
        self.plot = LivePlot(live)
        self.plot.pack(fill="both", expand=True, padx=4, pady=4)

        self.cal_frame = ttk.LabelFrame(plots, text="Calibration")
        self.cal_frame.grid(row=0, column=1, sticky="nsew", **pad)
        show = ttk.Frame(self.cal_frame)
        show.pack(anchor="w", padx=6, pady=(4, 0))
        ttk.Label(show, text="Show").pack(side="left")
        ttk.Combobox(show, textvariable=self.cal_channel_var, values=list(CHANNELS),
                     width=6, state="readonly").pack(side="left", padx=4)
        self.cal_plot = CalibrationPlot(self.cal_frame)
        self.cal_plot.pack(fill="both", expand=True, padx=4, pady=4)
        self.fit_var = tk.StringVar()
        ttk.Label(self.cal_frame, textvariable=self.fit_var).pack(anchor="w", padx=6, pady=(0, 4))

        result = ttk.LabelFrame(self.root, text="Last trial")
        result.grid(row=3, column=0, sticky="ew", **pad)
        big = ("TkDefaultFont", 16, "bold")
        self.mean_var = tk.StringVar(value="Mean: -")
        self.std_var = tk.StringVar(value="Std: -")
        self.abs_var = tk.StringVar()
        self.info_var = tk.StringVar()
        ttk.Label(result, textvariable=self.mean_var, font=big).grid(row=0, column=0, sticky="w", **pad)
        ttk.Label(result, textvariable=self.std_var, font=big).grid(row=0, column=1, sticky="w", padx=24)
        ttk.Label(result, textvariable=self.abs_var, font=big).grid(row=0, column=2, sticky="w", padx=24)
        ttk.Label(result, textvariable=self.info_var).grid(row=1, column=0, columnspan=3, sticky="w", **pad)

        history = ttk.LabelFrame(self.root, text="Trials")
        history.grid(row=4, column=0, sticky="nsew", **pad)
        buttons = ttk.Frame(history)
        buttons.grid(row=0, column=0, columnspan=2, sticky="w", pady=(0, 4))
        self.load_btn = ttk.Button(buttons, text="Load session...", command=self.load_session)
        self.load_btn.pack(side="left", padx=4)
        ttk.Button(buttons, text="Include / exclude selected",
                   command=self.toggle_selected).pack(side="left", padx=4)
        ttk.Label(buttons, text="Double-click a dye trial to include or exclude it from the fit",
                  foreground="#666").pack(side="left", padx=12)

        cols = ("use", "time", "channel", "water", "dye", "fraction", "mean", "std", "absorbance", "n")
        headings = ("Fit", "Recorded", "Channel", "Water (mL)", "Dye (mL)", "Dye fraction",
                    "Mean (V)", "Std (mV)", "Absorbance", "N")
        self.table = ttk.Treeview(history, columns=cols, show="headings", height=6)
        for col, heading in zip(cols, headings):
            self.table.heading(col, text=heading)
            self.table.column(col, width=50 if col == "use" else 90, anchor="center")
        self.table.column("time", width=120)
        self.table.grid(row=1, column=0, sticky="nsew")
        scroll = ttk.Scrollbar(history, orient="vertical", command=self.table.yview)
        scroll.grid(row=1, column=1, sticky="ns")
        self.table.configure(yscrollcommand=scroll.set)
        self.table.bind("<Double-1>", self.toggle_selected)
        self.root.rowconfigure(2, weight=3)
        self.root.rowconfigure(4, weight=1)
        self.root.columnconfigure(0, weight=1)
        history.rowconfigure(1, weight=1)
        history.columnconfigure(0, weight=1)

    def update_fraction(self, *_):
        """Show the dye fraction for the volumes currently entered."""
        try:
            water = parse_volume(self.water_var.get(), "water", allow_zero=False)
            dye = parse_volume(self.dye_var.get(), "dye", allow_zero=True)
            self.fraction_var.set(f"dye fraction = {dye / (water + dye):.5f}")
        except ValueError:
            self.fraction_var.set("")

    def selected_channels(self):
        choice = self.channel_var.get()
        return list(CHANNELS) if choice == BOTH else [choice]

    def follow_channel(self, *_):
        """Picking a single recording channel also shows its calibration."""
        if self.channel_var.get() in CHANNELS:
            self.cal_channel_var.set(self.channel_var.get())

    def refresh_calibration(self, latest=None):
        """Redraw the calibration plot and fit for the channel picked under Show."""
        channel = self.cal_channel_var.get()
        points = [tr for tr in self.trials if tr["channel"] == channel and tr["A"] is not None]
        used = [p for p in points if p["included"]]
        n_excluded = len(points) - len(used)
        fit = linear_fit([p["fraction"] for p in used], [p["A"] for p in used])
        self.cal_frame.config(text=f"Calibration: {channel}")
        self.cal_plot.set_data(points, fit, latest)
        excluded_note = f" ({n_excluded} excluded)" if n_excluded else ""
        if not fit:
            self.fit_var.set(f"{len(used)} dye trial(s) in the fit{excluded_note}: need at least "
                             "2 at different fractions to fit a line")
            return
        text = (f"A = {fit['slope']:.4g} × fraction {fit['intercept']:+.4g}    "
                f"n = {fit['n']}{excluded_note}")
        if "S" in fit:
            text += (f"    R² = {fit['r2']:.4f}    adj R² = {fit['adj_r2']:.4f}"
                     f"    S = {fit['S']:.4g}  (±2S = ±{2 * fit['S']:.4g})")
        self.fit_var.set(text)

    @staticmethod
    def table_values(tr):
        if tr["dye"] == 0:
            use, a = "", "I₀"
        elif tr["A"] is None:
            use, a = "", "-"
        else:
            use, a = ("✓" if tr["included"] else "✗"), f"{tr['A']:.4f}"
        recorded = tr["recorded"].replace("T", " ")[5:]  # MM-DD HH:MM:SS
        return (use, recorded, tr["channel"], f"{tr['water']:g}", f"{tr['dye']:g}",
                f"{tr['fraction']:.5f}", f"{tr['mean']:.5f}", f"{tr['std'] * 1000:.3f}", a, tr["n"])

    def add_trial(self, tr):
        """Add a trial to the session and to the top of the table."""
        self.trials.append(tr)
        iid = self.table.insert("", 0, values=self.table_values(tr))
        self.row_trial[iid] = tr

    def toggle_selected(self, *_):
        """Include or exclude the selected dye trials from the fit, and remember it on disk."""
        changed = False
        for iid in self.table.selection():
            tr = self.row_trial[iid]
            if tr["A"] is None:
                continue  # I0 trials and trials without an absorbance aren't in the fit anyway
            try:
                update_exclusion(tr["folder"], tr["file"], excluded=tr["included"])
            except OSError as exc:
                messagebox.showerror("Couldn't save the change", str(exc))
                break
            tr["included"] = not tr["included"]
            self.table.item(iid, values=self.table_values(tr))
            changed = True
        if changed:
            self.refresh_calibration()

    def load_session(self):
        """Replace the table and calibration with the trials in a saved summary CSV."""
        if self.trial is not None:
            messagebox.showinfo("Recording", "Wait for the current trial to finish.")
            return
        path = filedialog.askopenfilename(
            title="Load a calibration summary", initialdir=self.dir_var.get(),
            filetypes=[("Calibration summary", f"{SUMMARY_STEM}*.csv"), ("CSV files", "*.csv")])
        if not path:
            return
        path = Path(path)
        try:
            trials, latest_i0 = read_session(path)
        except (OSError, ValueError, KeyError) as exc:
            messagebox.showerror("Couldn't load session", str(exc))
            return
        self.table.delete(*self.table.get_children())
        self.trials, self.row_trial = [], {}
        for tr in trials:
            self.add_trial(tr)
        for ch, i0 in latest_i0.items():
            if ch in self.i0_vars:
                self.i0_vars[ch].set(f"{i0:.6f}")
        self.dir_var.set(str(path.parent))  # new trials are saved alongside the loaded session
        self.refresh_calibration()
        self.progress_var.set(f"Loaded {len(trials)} trials from {path.name}")

    def choose_dir(self):
        folder = filedialog.askdirectory(initialdir=self.dir_var.get())
        if folder:
            self.dir_var.set(folder)

    def refresh_ports(self):
        labels, best = serial_port_choices()
        self.port_box["values"] = labels
        if self.port_var.get() not in labels:
            self.port_var.set(labels[best if best is not None else 0] if labels else "")

    # ---------- connection ----------

    def toggle_connection(self):
        if self.ser:
            self.ser.close()
            self.ser = None
            self.conn_status.set("Not connected")
            self.connect_btn.config(text="Connect")
            self.record_btn.config(state="disabled")
            self.monitor_btn.config(state="disabled")
            return
        port = port_device(self.port_var.get())
        if not port:
            messagebox.showerror("No port", "Select the Arduino's serial port.")
            return
        self.connect_btn.config(state="disabled")
        self.conn_status.set(f"Connecting to {port} (the board resets, ~2 s)...")
        threading.Thread(target=self._connect_worker, args=(port,), daemon=True).start()

    def _connect_worker(self, port):
        ser = None
        try:
            ser = serial.Serial(port, BAUD, timeout=0.5)
            opened = time.monotonic()
            pinged = booted = False
            warning = ""
            while time.monotonic() - opened < 8:
                line = ser.readline().decode(errors="replace").strip()
                if line.startswith("BOOT"):
                    booted = True
                if line.startswith("WARN"):
                    warning = line[5:]
                if line == "READY":
                    self.events.put(("connected", (ser, warning)))
                    return
                if line.startswith("ERR"):
                    raise RuntimeError(line[4:])
                # If the board didn't reset on open, ask it directly.
                if not line and not pinged and time.monotonic() - opened > 3:
                    ser.write(b"PING\n")
                    pinged = True
            raise TimeoutError(no_response_message(port, booted))
        except Exception as exc:
            if ser:
                ser.close()
            self.events.put(("connect_error", str(exc)))

    # ---------- recording ----------

    def start_recording(self):
        water_text = self.water_var.get().strip()
        dye_text = self.dye_var.get().strip()
        try:
            water = parse_volume(water_text, "water", allow_zero=False)
            dye = parse_volume(dye_text, "dye", allow_zero=True)
        except ValueError as exc:
            messagebox.showerror("Volumes", str(exc))
            return
        try:
            duration = float(self.duration_var.get())
            if not 1 <= duration <= 60:
                raise ValueError
        except ValueError:
            messagebox.showerror("Duration", "Duration must be a number of seconds from 1 to 60.")
            return

        channels = self.selected_channels()
        i0s = {ch: None for ch in channels}
        if dye > 0:
            for ch in channels:
                try:
                    i0s[ch] = float(self.i0_vars[ch].get())
                    if i0s[ch] <= 0:
                        raise ValueError
                except ValueError:
                    i0s[ch] = None
            missing = [ch for ch in channels if i0s[ch] is None]
            if missing and not messagebox.askokcancel(
                    "No I₀",
                    f"There's no valid I₀ for {' or '.join(missing)}, so this trial won't get an "
                    "absorbance or appear on the calibration plot for it.\n\n"
                    "Record a 0 mL dye trial first, or type I₀ in.\n\nRecord anyway?"):
                return

        self.trial = {
            "channels": channels,
            "water_text": water_text,
            "dye_text": dye_text,
            "water": water,
            "dye": dye,
            "fraction": dye / (water + dye),
            "i0": i0s,
            "duration": duration,
            "data_dir": Path(self.dir_var.get()),
        }
        self.record_btn.config(state="disabled")
        self.monitor_btn.config(state="disabled")
        self.connect_btn.config(state="disabled")
        # The worker appends samples to these lists; poll_events plots them as they grow.
        self.live_times = []
        self.live_volts = {ch: [] for ch in channels}
        self.plot.reset(duration, channels)
        self.record_start = time.monotonic()
        threading.Thread(target=self._record_worker,
                         args=([CHANNELS[ch] for ch in channels], duration, self.live_times,
                               [self.live_volts[ch] for ch in channels]),
                         daemon=True).start()

    def _record_worker(self, inputs, duration, times, volt_lists):
        """Record one ADS1115 input ("R" command) or all of them at once ("B" command)."""
        try:
            self.ser.reset_input_buffer()
            ms = int(duration * 1000)
            self.ser.write((f"R {inputs[0]} {ms}\n" if len(inputs) == 1 else f"B {ms}\n").encode())
            started = False
            expected = None
            deadline = time.monotonic() + duration + 5
            while expected is None:
                if time.monotonic() > deadline:
                    raise TimeoutError("Arduino stopped responding during the trial.")
                line = self.ser.readline().decode(errors="replace").strip()
                if not line:
                    continue
                if line.startswith("ERR"):
                    hint = ("\n\nRecording both channels needs the updated firmware: "
                            "re-upload calibration_logger.ino."
                            if len(inputs) > 1 and "unknown command" in line else "")
                    raise RuntimeError(f"Arduino: {line[4:]}{hint}")
                if line == "START":
                    started = True
                elif line.startswith("END"):
                    expected = int(line.split()[1])
                elif started:
                    fields = line.split(",")
                    if len(fields) != 1 + len(volt_lists):
                        raise RuntimeError(f"Unexpected line from the Arduino: {line!r}")
                    t_s, values = int(fields[0]) / 1e6, [float(v) for v in fields[1:]]
                    times.append(t_s)   # times first, so no volts list gets ahead of times
                    for volts, v in zip(volt_lists, values):
                        volts.append(v)
            if len(times) != expected:
                raise RuntimeError(f"Received {len(times)} of {expected} samples; "
                                   "the trial was not saved. Try again.")
            self.events.put(("trial_done", (times, volt_lists)))
        except Exception as exc:
            self.events.put(("trial_error", str(exc)))

    def finish_trial(self, times, volt_lists):
        """Save each channel to its own CSV and summary row, then update the display."""
        t = self.trial
        n = len(times)
        rate = (n - 1) / (times[-1] - times[0]) if n > 1 and times[-1] > times[0] else 0.0
        stamp = datetime.now()
        t["data_dir"].mkdir(parents=True, exist_ok=True)
        summary = summary_path(t["data_dir"])

        results = []  # (channel, file name, mean, std, trial)
        for ch, volts in zip(t["channels"], volt_lists):
            mean = statistics.fmean(volts)
            std = statistics.stdev(volts) if n > 1 else 0.0
            # A 0 mL dye trial becomes this channel's new I0; dye trials use the I0 set when they started.
            i0_used = mean if t["dye"] == 0 else t["i0"][ch]
            absorbance, _ = absorbance_of(i0_used, mean, std) if t["dye"] > 0 else (None, None)

            name = (f"{ch}_{filename_part(t['water_text'])}mLwater_"
                    f"{filename_part(t['dye_text'])}mLdye_{stamp:%Y%m%d-%H%M%S}.csv")
            with open(t["data_dir"] / name, "w", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(["time_s", "voltage_V"])
                writer.writerows((f"{ti:.6f}", f"{v:.5f}") for ti, v in zip(times, volts))

            new_summary = not summary.exists()
            with open(summary, "a", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=SUMMARY_FIELDS)
                if new_summary:
                    writer.writeheader()
                writer.writerow({
                    "recorded_at": stamp.isoformat(timespec="seconds"),
                    "channel": ch,
                    "water_mL": t["water"],
                    "dye_mL": t["dye"],
                    "dye_fraction": f"{t['fraction']:.6f}",
                    "mean_V": f"{mean:.6f}",
                    "std_V": f"{std:.6f}",
                    "n_samples": n,
                    "sample_rate_Hz": f"{rate:.1f}",
                    "I0_V": f"{i0_used:.6f}" if i0_used else "",
                    "absorbance": f"{absorbance:.6f}" if absorbance is not None else "",
                    "file": name,
                })
            tr = make_trial(name, t["data_dir"], stamp.isoformat(timespec="seconds"), ch,
                            t["water"], t["dye"], mean, std, n, i0_used)
            results.append((ch, name, mean, std, tr))

        # Update the display only after all files are safely written.
        channels = t["channels"]
        self.plot.set_data(times, dict(zip(channels, volt_lists)),
                           {ch: mean for ch, _, mean, _, _ in results})
        prefix = (lambda ch: f"{ch} ") if len(channels) > 1 else (lambda ch: "")
        abs_lines = []
        for ch, _, mean, std, tr in results:
            self.add_trial(tr)
            if t["dye"] == 0:
                self.i0_vars[ch].set(f"{mean:.6f}")
                abs_lines.append(f"New I₀ for {ch}")
            elif tr["A"] is not None:
                abs_lines.append(f"{prefix(ch)}A = {tr['A']:.4f}")
            else:
                abs_lines.append(f"{prefix(ch)}no absorbance (no I₀)")
        self.mean_var.set("\n".join(f"{prefix(ch)}Mean: {mean:.5f} V" for ch, _, mean, _, _ in results))
        self.std_var.set("\n".join(f"{prefix(ch)}Std: {std * 1000:.3f} mV" for ch, _, _, std, _ in results))
        self.abs_var.set("\n".join(abs_lines))
        self.info_var.set(f"{' + '.join(channels)}, {t['water_text']} mL water + {t['dye_text']} mL dye "
                          f"(fraction {t['fraction']:.5f}): {n} samples per channel at {rate:.0f} Hz, "
                          f"saved {', '.join(name for _, name, _, _, _ in results)}")

        # Show the calibration for the channel just recorded (or keep the current view for both).
        if len(channels) == 1 and self.cal_channel_var.get() != channels[0]:
            self.cal_channel_var.set(channels[0])
        shown = next((tr for ch, _, _, _, tr in results
                      if ch == self.cal_channel_var.get() and tr["A"] is not None), None)
        self.refresh_calibration(latest=shown)

    def end_trial(self):
        self.trial = None
        self.record_start = None
        self.record_btn.config(state="normal")
        self.monitor_btn.config(state="normal")
        self.connect_btn.config(state="normal")

    # ---------- monitor ----------

    def toggle_monitor(self):
        """Start or stop streaming A0 and A1 to the live plot (nothing is saved)."""
        if self.monitoring:
            self.monitoring["stop"].set()  # the worker finishes its current chunk, then stops
            self.monitor_btn.config(text="Stopping...", state="disabled")
            return
        source = self.source_var.get()
        if source == ADS_SOURCE:
            labels, command = list(CHANNELS), f"B {MONITOR_CHUNK_MS}"
        else:
            pin = MONITOR_SOURCES.index(source) - 1
            labels, command = [f"Mega A{pin}"], f"D {pin} {MONITOR_CHUNK_MS}"
        keep = 4000  # samples per channel, comfortably more than the plot window
        self.monitoring = {
            "stop": threading.Event(),
            "labels": labels,
            "times": deque(maxlen=keep),
            "traces": {ch: deque(maxlen=keep) for ch in labels},
        }
        self.source_box.config(state="disabled")
        self.record_btn.config(state="disabled")
        self.connect_btn.config(state="disabled")
        self.load_btn.config(state="disabled")
        self.monitor_btn.config(text="Stop monitor")
        self.plot.xlabel = f"Time (s), last {MONITOR_WINDOW_S:g} s"
        self.plot.reset(MONITOR_WINDOW_S, labels)
        self.progress_var.set("Monitoring...")
        threading.Thread(target=self._monitor_worker,
                         args=(self.monitoring["stop"], command, len(labels)), daemon=True).start()

    def _monitor_worker(self, stop, command, n_channels):
        """Request back-to-back chunks ("B" or "D" command) and post the samples in small batches."""
        try:
            self.ser.reset_input_buffer()
            while not stop.is_set():
                self.ser.write(f"{command}\n".encode())
                base = None
                times, volts = [], [[] for _ in range(n_channels)]
                deadline = time.monotonic() + MONITOR_CHUNK_MS / 1000 + 5
                while True:
                    if time.monotonic() > deadline:
                        raise TimeoutError("Arduino stopped responding.")
                    line = self.ser.readline().decode(errors="replace").strip()
                    if not line:
                        continue
                    if line.startswith("ERR"):
                        hint = ("\n\nMonitor needs the updated firmware: re-upload calibration_logger.ino."
                                if "unknown command" in line else "")
                        raise RuntimeError(f"Arduino: {line[4:]}{hint}")
                    if line == "START":
                        base = time.monotonic()  # chunk timestamps restart at 0; place them on the PC clock
                    elif line.startswith("END"):
                        break
                    elif base is not None:
                        fields = line.split(",")
                        if len(fields) != 1 + n_channels:
                            continue
                        times.append(base + int(fields[0]) / 1e6)
                        for lst, v in zip(volts, fields[1:]):
                            lst.append(float(v))
                        if len(times) >= 15:
                            self.events.put(("monitor_data", (times, volts)))
                            times, volts = [], [[] for _ in range(n_channels)]
                if times:
                    self.events.put(("monitor_data", (times, volts)))
        except Exception as exc:
            self.events.put(("monitor_error", str(exc)))
        else:
            self.events.put(("monitor_stopped", None))

    def draw_monitor(self):
        times = list(self.monitoring["times"])
        if not times:
            return
        now = times[-1]
        start = bisect_left(times, now - MONITOR_WINDOW_S)
        recent = bisect_left(times, now - 1.0)
        traces, readout = {}, []
        for ch, values in self.monitoring["traces"].items():
            values = list(values)
            traces[ch] = values[start:]
            last = values[recent:]
            if len(last) > 1:
                readout.append(f"{ch} {statistics.fmean(last):.4f} V ± {statistics.stdev(last) * 1000:.2f} mV")
        self.plot.set_data([t - (now - MONITOR_WINDOW_S) for t in times[start:]], traces)
        self.progress_var.set("Monitoring (last 1 s):  " + "     ".join(readout))

    def end_monitor(self, text):
        self.monitoring = None
        self.plot.xlabel = "Time (s)"
        self.monitor_btn.config(text="Monitor", state="normal")
        self.source_box.config(state="readonly")
        self.record_btn.config(state="normal")
        self.connect_btn.config(state="normal")
        self.load_btn.config(state="normal")
        self.progress_var.set(text)

    # ---------- event loop ----------

    def poll_events(self):
        while True:
            try:
                kind, payload = self.events.get_nowait()
            except queue.Empty:
                break
            if kind == "connected":
                self.ser, warning = payload
                self.conn_status.set(f"Connected to {self.ser.port}"
                                     + (f"  (warning: {warning})" if warning else ""))
                self.connect_btn.config(text="Disconnect", state="normal")
                self.record_btn.config(state="normal")
                self.monitor_btn.config(state="normal")
            elif kind == "connect_error":
                self.conn_status.set("Not connected")
                self.connect_btn.config(state="normal")
                messagebox.showerror("Connection failed", payload)
            elif kind == "trial_done":
                try:
                    self.finish_trial(*payload)
                    self.progress_var.set("Done")
                except OSError as exc:
                    self.progress_var.set("Save failed")
                    messagebox.showerror("Save failed", str(exc))
                self.end_trial()
            elif kind == "trial_error":
                self.progress_var.set("Trial failed")
                self.end_trial()
                messagebox.showerror("Trial failed", payload)
            elif kind == "monitor_data" and self.monitoring:
                times, volts = payload
                self.monitoring["times"].extend(times)
                for ch, values in zip(self.monitoring["labels"], volts):
                    self.monitoring["traces"][ch].extend(values)
            elif kind == "monitor_stopped":
                self.end_monitor("Monitor stopped")
            elif kind == "monitor_error":
                self.end_monitor("Monitor failed")
                messagebox.showerror("Monitor failed", payload)

        if self.record_start is not None:
            elapsed = min(time.monotonic() - self.record_start, self.trial["duration"])
            self.progress_var.set(f"Recording... {elapsed:.1f} / {self.trial['duration']:g} s")
            self.plot_tick = (self.plot_tick + 1) % 2  # redraw every other poll, ~10 Hz
            if self.plot_tick == 0:
                n = min(len(v) for v in self.live_volts.values())
                self.plot.set_data(self.live_times[:n],
                                   {ch: v[:n] for ch, v in self.live_volts.items()})
        elif self.monitoring:
            self.plot_tick = (self.plot_tick + 1) % 2
            if self.plot_tick == 0:
                self.draw_monitor()

        self.root.after(50, self.poll_events)

    def on_close(self):
        if self.ser:
            self.ser.close()
        self.root.destroy()


if __name__ == "__main__":
    root = tk.Tk()
    CalibrationApp(root)
    root.mainloop()
