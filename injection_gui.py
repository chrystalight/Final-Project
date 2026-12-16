"""Injection test: record a dye injection on the OA optical cell together with
the OA pressure sensor, and work out how much dye went past the cell, showing
every step of the processing.

Pairs with calibration_logger/calibration_logger.ino (v2 or later), the same
firmware as the calibration GUI. Wiring on the ADS1115: OA OPT101 on A0, OA
pressure sensor on A2.

With the pump off, press "Zero flow (pump off)" once per session. Then start
the pump, enter the volume injected, press Record, and inject when prompted
(after the baseline). Six plots follow the processing in order:

  1. raw voltage from the OPT101                                (live)
  2. filtered voltage: running median, then running mean       (live)
  3. absorbance log10(I0 / V), with I0 from the baseline        (live)
  4. dye fraction from the cell's calibration curve             (after recording)
  5. OA flow Q(t) from the pressure sensor's flow calibration   (live)
  6. dye flow Q(t) x c(t); its area is the dye volume           (after recording)

After the recording the dye pulse is integrated (see injection_analysis.py)
and the dye volume (and mass), recovery and implied flow are shown with ±2σ
uncertainties. Entering a flow by hand overrides the pressure sensor.

Each recording is saved to injection_data/ as a raw trace CSV plus a
_processed.csv of the signals behind the result, and every analysis is
appended to injection_log.csv in the same folder. Saved traces can be
analysed again with different inputs.

Requires: pip install pyserial
"""

import csv
import math
import re
import queue
import statistics
import threading
import time
import tkinter as tk
from datetime import datetime
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import serial
import serial.tools.list_ports

import injection_analysis as ia
from calibration_gui import (BAUD, LivePlot, PlotCanvas, draw_axes, filename_part,
                             no_response_message, port_device, serial_port_choices)

DATA_DIR = ia.HERE / "injection_data"
LOG_FIELDS = [
    "analysed_at", "trace", "catheter_aim", "channel", "injected_mL", "stock", "stock_fraction", "flow_source",
    "flow_mL_min", "flow_unc_pct", "pressure_zero_V", "mean_flow_mL_min", "sd_mean_flow",
    "baseline_s", "I0_V", "sigma_base_A", "pulse_start_s", "pulse_end_s", "peak_fraction",
    "integral_s", "sd_integral_s", "dye_mL", "sd_dye_mL", "dye_density_g_mL", "dye_mg",
    "recovery", "sd_recovery", "implied_flow_mL_min", "sd_implied_flow", "above_range",
    "calibration_files", "flow_calibration_files", "warnings",
]  # sd_ columns are 1σ
LOG_NAME = "injection_log_v3.csv"  # new columns (catheter_aim), so a new file next to the older logs
CATHETER_AIMS = ("ICA", "OA", "Both")  # the original trial types (older files use these)


def trial_label_part(text):
    """Trial type typed by the user, made safe for the file name: letters and digits, with any
    other run of characters turned into one underscore ("slow OA" -> "slow_OA")."""
    return re.sub(r"[^A-Za-z0-9]+", "_", text.strip()).strip("_")


def trial_label_from_name(name):
    """The trial type in a trace file name (..._aim-<type>_YYYYMMDD-HHMMSS.csv), or ''."""
    m = re.search(r"_aim-(\w+?)_\d{8}-\d{6}", name)
    return m[1] if m else ""
MAX_DURATION_S = 1800   # the firmware's limit (30 min)
INJECT_DELAY_S = 0.5    # prompt a little after the baseline window ends
RATE_ONE_HZ = 155.5     # sample rate the firmware achieves on one input, for sizing the live filters
RATE_TWO_HZ = 80.3      # ... and on two inputs (optical + pressure)
# FIXED WIRING (permanent; the GUI shows these, it never asks):
#   ADS A0 = ICA OPT101 cell     ADS A1 = OA OPT101 cell
#   ADS A2 = OA pressure sensor  ADS A3 = ICA pressure sensor
PRESSURE_CHANNELS = {"ADS A0": 0, "ADS A1": 1, "ADS A2": 2, "ADS A3": 3, "none": None}  # pressure inputs
ICA_ZERO_COL = "ica_pressure_zero_V"  # trace column holding the ICA sensor's pump-off zero (same every row)
# The ICA sensor is the same model as the OA one but has no flow calibration of its own yet,
# so its flow uses the OA calibration's slope with its own pump-off zero (provisional).
# Every recording reads all of these at once (firmware "M" command; 99 = Hall pulses),
# so whichever input the optical cell is really on, it's in the saved trace.
# trace column -> (firmware input, label in the live view)
RECORD_INPUTS = {
    "ads_A0_V": (0, "ADS A0"),
    "ads_A1_V": (1, "ADS A1"),
    "ads_A2_V": (2, "ADS A2"),
    "ads_A3_V": (3, "ADS A3"),
    "hall_pulses": (99, "Inlet Hall flow"),
    "tank_temp_C": (98, "Tank temperature"),  # DS18B20 on pin 39, factory calibration
}
# Each cell keeps the input it was on in the dilution series (the bright cell is still on A0),
# so the calibration follows the input: a cell on ADS A1 uses the A1 dilution curve.


def cal_channel_for(source, fallback):
    ch = source.split()[-1]
    return ch if ch in ("A0", "A1") else fallback

HALL_COL = "hall_pulses"
TEMP_COL = "tank_temp_C"
TEMP_NONE = -100.0      # the firmware sends -127 when no DS18B20 answers
TEMP_SMOOTH_S = 10.0    # the DS18B20 updates every 0.76 s in 0.0625 °C steps
DERIV_SMOOTH_S = 0.5    # running mean before differentiating
DERIV_SPAN_S = 0.25     # derivative = slope over +/- this many seconds


def sample_rate(ts):
    return (len(ts) - 1) / (ts[-1] - ts[0]) if len(ts) > 1 and ts[-1] > ts[0] else 50.0


def hall_hz(ts, pulses, window=1.0):
    """Pulses per second over the trailing window."""
    out, j = [], 0
    for i, t in enumerate(ts):
        while ts[j] < t - window:
            j += 1
        out.append((pulses[i] - pulses[j]) / (t - ts[j]) if t > ts[j] else 0.0)
    return out


def derivative(ts, ys):
    """(smoothed signal, its time derivative per second)."""
    rate = sample_rate(ts)
    sm = ia.moving_average(ys, max(1, round(DERIV_SMOOTH_S * rate)))
    k = max(1, round(DERIV_SPAN_S * rate))
    n = len(sm)
    out = []
    for i in range(n):
        a, b = max(0, i - k), min(n - 1, i + k)
        out.append((sm[b] - sm[a]) / (ts[b] - ts[a]) if ts[b] > ts[a] else 0.0)
    return sm, out
# optical source -> (trace column, calibration channel)
SOURCES = {f"ADS A{i}": (f"ads_A{i}_V", None) for i in range(4)}
RATE_ALL_HZ = 37.0      # pass rate with all six inputs (measured 36.9 Hz), for sizing the live filters
ZERO_S = 5              # length of the pump-off zero reading
MONITOR_WINDOW_S = 10.0  # seconds of history the monitor shows
MONITOR_CHUNK_MS = 1000  # the monitor asks the Arduino for back-to-back chunks this long
STOCKS = {"straight dye": 1.0, "50% mix": 0.5, "33% mix": 1 / 3}  # what was injected

RAW = "#7a7a7a"
FILTERED = "#1f5fbf"
ABSORB = "#7b3fa0"
FRACTION = "#2a7d4b"
FLOW = "#1f8a9a"
FLUX = "#b5651d"
BASE_SHADE = "#ececec"
PULSE_SHADE = "#f6d2b3"
LIMIT = "#c0392b"
NOTE = "#555"


def pixel_columns(ts, ys, xmap):
    """Group samples by canvas pixel column: [(px, min, max, mean)], so long traces draw fast
    and short spikes stay visible."""
    cols = []
    for t, y in zip(ts, ys):
        px = int(xmap(t))
        if cols and cols[-1][0] == px:
            c = cols[-1]
            c[1], c[2], c[3], c[4] = min(c[1], y), max(c[2], y), c[3] + y, c[4] + 1
        else:
            cols.append([px, y, y, y, 1])
    return [(px, lo, hi, s / n) for px, lo, hi, s, n in cols]


class TracePlot(PlotCanvas):
    """One processing stage against time. Shows any number of traces, shaded time spans
    (baseline, pulse), dashed reference lines and a filled area under part of a trace."""

    def __init__(self, parent, ylabel, empty_text, min_span, height=150):
        self.ylabel, self.empty_text, self.min_span = ylabel, empty_text, min_span
        self.xmin, self.xmax, self.traces, self.spans, self.lines, self.fill = 0.0, 10.0, [], [], [], None
        self.xlabel = "Time (s)"
        super().__init__(parent, width=420, height=height)
        self.note_var = tk.StringVar()
        ttk.Label(self, textvariable=self.note_var, foreground=NOTE).pack(anchor="w", padx=4)

    def show(self, xmax, traces=(), spans=(), lines=(), fill=None, note="", empty_text=None,
             xmin=0.0, xlabel="Time (s)"):
        """traces: [(ts, ys, colour)] drawn as a min/max band per pixel (raw data), or
        [(ts, ys, colour, width)] drawn as a smooth line; spans: [(t0, t1, colour, label)];
        lines: [(y, colour, label)], drawn when inside the traces' range;
        fill: (ts, ys, colour), filled down to zero; note: a line of text under the plot.
        Only xmin..xmax is shown."""
        self.xmin, self.xlabel = xmin, xlabel
        self.xmax = max(xmax, xmin + 1e-6)
        self.traces = [self._clip(tr) for tr in traces]
        self.spans, self.lines = list(spans), list(lines)
        self.fill = self._clip(fill) if fill else None
        self.note_var.set(note)
        if empty_text is not None:
            self.empty_text = empty_text
        self.draw()

    def _clip(self, trace):
        """The part of a trace inside xmin..xmax."""
        ts, ys = trace[0], trace[1]
        if not ts or (self.xmin <= min(ts[0], ts[-1]) and max(ts[0], ts[-1]) <= self.xmax):
            return trace
        keep = [i for i, t in enumerate(ts) if self.xmin <= t <= self.xmax]
        return ([ts[i] for i in keep], [ys[i] for i in keep]) + tuple(trace[2:])

    def draw(self):
        if not self.ready():
            return
        values = [y for tr in self.traces for y in tr[1]]
        if not values:
            self.message(self.empty_text)
            return
        lo, hi = min(values), max(values)
        if hi - lo < self.min_span:
            mid = (hi + lo) / 2
            lo, hi = mid - self.min_span / 2, mid + self.min_span / 2
        pad = (hi - lo) * 0.08
        lo, hi = lo - pad, hi + pad
        c = self.canvas
        xmap, ymap = draw_axes(c, self.xmin, self.xmax, lo, hi, self.xlabel, self.ylabel,
                               margins=(70, 12, 10, 36))

        under = []  # shading drawn beneath the grid and traces
        for t0, t1, colour, label in self.spans:
            t0, t1 = max(t0, self.xmin), min(t1, self.xmax)
            if t1 <= t0:
                continue
            under.append(c.create_rectangle(xmap(t0), ymap(hi), xmap(t1), ymap(lo),
                                            fill=colour, outline=""))
            if label:
                c.create_text(xmap(t0) + 3, ymap(hi) + 2, text=label, anchor="nw", fill="#777")
        if self.fill and self.fill[0]:
            ts, ys, colour = self.fill
            cols = pixel_columns(ts, ys, xmap)
            base = ymap(min(max(0.0, lo), hi))
            poly = [cols[0][0], base] + [v for px, _l, _h, mean in cols for v in (px, ymap(mean))]
            poly += [cols[-1][0], base]
            under.append(c.create_polygon(*poly, fill=colour, outline=""))
        for item in under:
            c.tag_lower(item)

        for y, colour, label in self.lines:
            if lo <= y <= hi:
                c.create_line(xmap(self.xmin), ymap(y), xmap(self.xmax), ymap(y), fill=colour, dash=(5, 3))
                if label:
                    c.create_text(xmap(self.xmax) - 4, ymap(y) - 2, text=label, anchor="se", fill=colour)
        for tr in self.traces:
            ts, ys, colour = tr[:3]
            points = []
            if len(tr) > 3:  # smooth line through the mean of each pixel column
                for px, _ylo, _yhi, mean in pixel_columns(ts, ys, xmap):
                    points += [px, ymap(mean)]
                if len(points) >= 4:
                    c.create_line(*points, fill=colour, width=tr[3])
                continue
            for px, ylo, yhi, _mean in pixel_columns(ts, ys, xmap):
                points += [px, ymap(ylo), px, ymap(yhi)]
            if len(points) >= 4:
                c.create_line(*points, fill=colour)


class InputsPlot(LivePlot):
    """The calibration GUI's stacked monitor, with each panel's own unit."""
    UNITS = {RECORD_INPUTS[HALL_COL][1]: "pulses/s", RECORD_INPUTS[TEMP_COL][1]: "°C"}

    def draw_panel(self, ch, times, volts, margins, last):
        before = set(self.canvas.find_all())
        super().draw_panel(ch, times, volts, margins, last)
        unit = self.UNITS.get(ch)
        if unit:
            c = self.canvas
            for item in set(c.find_all()) - before:  # only this panel's items
                if c.type(item) == "text":
                    text = c.itemcget(item, "text")
                    if text == f"{ch} voltage (V)":
                        c.itemconfigure(item, text=f"{ch} ({unit})")
                    elif text.startswith("mean ") and text.endswith(" V"):
                        c.itemconfigure(item, text=text[:-2] + " " + unit)


class LiveProcessor:
    """The same filters and absorbance as injection_analysis.analyze, computed as samples
    arrive. Centred windows need samples on both sides, so the newest few values are
    provisional and are recomputed as more samples come in. The final result always
    comes from analyze() on the complete trace."""

    def __init__(self, baseline_s, rate_hz):
        self.baseline_s = baseline_s
        self.hm = round(ia.MEDIAN_S * rate_hz / 2)      # median half-window
        self.hs = max(1, round(ia.SMOOTH_S * rate_hz)) // 2  # mean half-window
        self.median, self.smooth, self.A = [], [], []
        self.med_final = self.smooth_final = 0
        self.i0 = None
        self.i0_final = False

    def update(self, times, volts):
        n = len(volts)
        for i in range(self.med_final, n):
            window = sorted(volts[max(0, i - self.hm):i + self.hm + 1])
            value = window[len(window) // 2]
            if i < len(self.median):
                self.median[i] = value
            else:
                self.median.append(value)
        self.med_final = max(0, n - self.hm)

        start = self.smooth_final
        for i in range(start, n):
            window = self.median[max(0, i - self.hs):i + self.hs + 1]
            value = sum(window) / len(window)
            if i < len(self.smooth):
                self.smooth[i] = value
            else:
                self.smooth.append(value)
        self.smooth_final = max(0, n - self.hm - self.hs)

        # I0: mean of the filtered baseline, provisional until the baseline is over.
        if not self.i0_final and n:
            base = [i for i in range(n) if times[i] - times[0] < self.baseline_s]
            done = times[-1] - times[0] >= self.baseline_s and base[-1] < self.smooth_final
            if base:
                self.i0 = statistics.fmean(self.smooth[i] for i in base)
                self.i0_final = done
                start = 0  # I0 changed: recompute every absorbance
        if self.i0 and self.i0 > 0:
            del self.A[start:]
            self.A += [math.log10(self.i0 / max(v, 1e-6)) for v in self.smooth[start:n]]


class InjectionApp:
    def __init__(self, root):
        self.root = root
        root.title("Injection Test")
        self.ser = None
        self.events = queue.Queue()  # (kind, payload) from worker threads
        self.recording = None        # settings of the recording in progress
        self.record_start = None
        self.live_times, self.live_volts, self.live_press = [], [], []
        self.live_cols = {}          # every recorded input, by trace column
        self.live = None             # LiveProcessor during a recording
        self.plot_tick = 0
        self.cal_paths = ia.default_calibration_paths()
        self.cal = None
        self.flow_cal_paths = ia.default_flow_calibration_paths()
        self.flow_cal = None
        self.zero_V = None           # pump-off pressure voltage measured this session
        self.ica_zero_V = None       # ... and the ICA pressure sensor's
        self.zeroing = False
        self.trace = None            # {"times", "volts", "pressure", "zero_V", "path"} on screen
        self._build_ui()
        self.refresh_ports()
        self.load_calibration()
        self.load_flow_calibration()
        self.show_zero()
        self.clear_plots(10)
        root.protocol("WM_DELETE_WINDOW", self.on_close)
        root.after(50, self.poll_events)

    # ---------- UI ----------

    def _build_ui(self):
        pad = {"padx": 6, "pady": 3}

        top = ttk.Frame(self.root)
        top.grid(row=0, column=0, sticky="ew")
        top.columnconfigure(1, weight=1)

        conn = ttk.LabelFrame(top, text="Arduino")
        conn.grid(row=0, column=0, sticky="nsew", **pad)
        self.port_var = tk.StringVar()
        self.port_box = ttk.Combobox(conn, textvariable=self.port_var, width=28, state="readonly")
        self.port_box.grid(row=0, column=0, **pad)
        ttk.Button(conn, text="Refresh", command=self.refresh_ports).grid(row=0, column=1, **pad)
        self.connect_btn = ttk.Button(conn, text="Connect", command=self.toggle_connection)
        self.connect_btn.grid(row=0, column=2, **pad)
        self.conn_status = tk.StringVar(value="Not connected")
        ttk.Label(conn, textvariable=self.conn_status).grid(row=1, column=0, columnspan=3, sticky="w", **pad)

        setup = ttk.LabelFrame(top, text="Injection")
        setup.grid(row=0, column=1, sticky="nsew", **pad)
        setup.columnconfigure(7, weight=1)

        ttk.Label(setup, text="OA cell").grid(row=0, column=0, sticky="w", **pad)
        self.channel_var = tk.StringVar(value="ADS A1")
        ttk.Label(setup, textvariable=self.channel_var).grid(row=0, column=1, sticky="w", **pad)
        self.channel_var.trace_add("write", lambda *_: self.source_changed())
        self.cal_var = tk.StringVar()
        ttk.Label(setup, textvariable=self.cal_var, wraplength=700, justify="left",
                  foreground=NOTE).grid(row=0, column=2, columnspan=6, sticky="w", **pad)
        ttk.Button(setup, text="Calibration files...", command=self.choose_calibration).grid(
            row=0, column=8, sticky="ew", **pad)

        ttk.Label(setup, text="OA pressure").grid(row=1, column=0, sticky="w", **pad)
        self.pressure_var = tk.StringVar(value="ADS A2")
        self.pressure_var.trace_add("write", lambda *_: self.source_changed())
        ttk.Label(setup, textvariable=self.pressure_var).grid(row=1, column=1, sticky="w", **pad)
        self.flow_cal_var = tk.StringVar()
        ttk.Label(setup, textvariable=self.flow_cal_var, wraplength=700, justify="left",
                  foreground=NOTE).grid(row=1, column=2, columnspan=6, sticky="w", **pad)
        ttk.Button(setup, text="Flow calibration...", command=self.choose_flow_calibration).grid(
            row=1, column=8, sticky="ew", **pad)

        self.zero_btn = ttk.Button(setup, text="Zero flow (pump off)", command=self.start_zero,
                                   state="disabled")
        self.zero_btn.grid(row=2, column=0, columnspan=2, sticky="w", **pad)
        self.zero_var = tk.StringVar()
        ttk.Label(setup, textvariable=self.zero_var, foreground=NOTE).grid(
            row=2, column=2, columnspan=7, sticky="w", **pad)

        ttk.Label(setup, text="Injected (mL)").grid(row=3, column=0, sticky="w", **pad)
        self.injected_var = tk.StringVar()
        ttk.Entry(setup, textvariable=self.injected_var, width=8).grid(row=3, column=1, sticky="w", **pad)
        self.stock_var = tk.StringVar(value="straight dye")
        ttk.Combobox(setup, textvariable=self.stock_var, values=list(STOCKS), width=12,
                     state="readonly").grid(row=3, column=2, sticky="w", **pad)
        ttk.Label(setup, text="Flow (mL/min)").grid(row=3, column=3, sticky="e", **pad)
        self.flow_var = tk.StringVar()
        ttk.Entry(setup, textvariable=self.flow_var, width=8).grid(row=3, column=4, sticky="w", **pad)
        ttk.Label(setup, text="±").grid(row=3, column=5, sticky="e")
        self.flow_unc_var = tk.StringVar(value="5")
        ttk.Entry(setup, textvariable=self.flow_unc_var, width=4).grid(row=3, column=6, sticky="w", **pad)
        ttk.Label(setup, text="%   (leave flow blank to use the pressure sensor)        "
                              "Dye density (g/mL)", foreground=NOTE).grid(row=3, column=7, sticky="w")
        self.density_var = tk.StringVar(value="1.00")
        ttk.Entry(setup, textvariable=self.density_var, width=6).grid(row=3, column=8, sticky="w", **pad)

        ttk.Label(setup, text="ICA cell").grid(row=5, column=0, sticky="w", **pad)
        self.ica_var = tk.StringVar(value="ADS A0")
        ttk.Label(setup, textvariable=self.ica_var).grid(row=5, column=1, sticky="w", **pad)
        ttk.Label(setup, text="ICA flow (mL/min)").grid(row=5, column=3, sticky="e", **pad)
        self.ica_flow_var = tk.StringVar()
        ttk.Entry(setup, textvariable=self.ica_flow_var, width=8).grid(row=5, column=4, sticky="w", **pad)
        ttk.Label(setup, text="(blank = from the ICA pressure sensor below)",
                  foreground=NOTE).grid(row=5, column=5, columnspan=4, sticky="w")
        ttk.Label(setup, text="Trial type", font=("TkDefaultFont", 10, "bold")).grid(
            row=7, column=0, sticky="w", **pad)
        self.aim_var = tk.StringVar()
        ttk.Entry(setup, textvariable=self.aim_var, width=22).grid(
            row=7, column=1, columnspan=2, sticky="w", **pad)
        ttk.Label(setup, text="(free text, set before every recording, e.g. expert, OA, junction, ICA, "
                              "slow OA, bubble: it goes in the file name and the log)", foreground=NOTE).grid(
            row=7, column=3, columnspan=6, sticky="w", **pad)
        ttk.Label(setup, text="ICA pressure").grid(row=6, column=0, sticky="w", **pad)
        self.ica_pressure_var = tk.StringVar(value="ADS A3")
        self.ica_pressure_var.trace_add("write", lambda *_: (self.show_zero(), self.source_changed()))
        ttk.Label(setup, textvariable=self.ica_pressure_var).grid(row=6, column=1, sticky="w", **pad)
        ttk.Label(setup, text="Same model as the OA sensor: uses the OA flow calibration's slope with its "
                              "own pump-off zero (provisional until it's calibrated)",
                  foreground=NOTE).grid(row=6, column=2, columnspan=7, sticky="w", **pad)

        ttk.Label(setup, text="Baseline (s)").grid(row=4, column=0, sticky="w", **pad)
        self.baseline_var = tk.StringVar(value="5")
        ttk.Spinbox(setup, textvariable=self.baseline_var, from_=2, to=30, increment=1, width=6).grid(
            row=4, column=1, sticky="w", **pad)
        ttk.Label(setup, text="Record for (s)").grid(row=4, column=3, sticky="e", **pad)
        self.duration_var = tk.StringVar(value="60")
        ttk.Spinbox(setup, textvariable=self.duration_var, from_=10, to=MAX_DURATION_S, increment=10,
                    width=6).grid(row=4, column=4, sticky="w", **pad)
        ttk.Label(setup, text="Save to").grid(row=4, column=5, columnspan=2, sticky="e", **pad)
        self.dir_var = tk.StringVar(value=str(DATA_DIR))
        ttk.Entry(setup, textvariable=self.dir_var).grid(row=4, column=7, sticky="ew", **pad)
        ttk.Button(setup, text="Browse", command=self.choose_dir).grid(row=4, column=8, sticky="ew", **pad)

        controls = ttk.Frame(self.root)
        controls.grid(row=1, column=0, sticky="ew", padx=6)
        self.record_btn = ttk.Button(controls, text="Record", command=self.start_recording, state="disabled")
        self.record_btn.pack(side="left", padx=4, pady=2)
        self.monitor_btn = ttk.Button(controls, text="Monitor", command=self.toggle_monitor, state="disabled")
        self.monitor_btn.pack(side="left", padx=4, pady=2)
        self.monitor_stop = None     # threading.Event while the monitor runs
        self.mon_lock = threading.Lock()
        self.mon_times, self.mon_cols = [], {}
        self.open_btn = ttk.Button(controls, text="Analyse saved trace...", command=self.choose_trace)
        self.open_btn.pack(side="left", padx=4)
        self.reanalyse_btn = ttk.Button(controls, text="Re-analyse", command=self.analyse, state="disabled")
        self.save_as_btn = ttk.Button(controls, text="Save trace as...", command=self.save_trace_as,
                                      state="disabled")
        self.reanalyse_btn.pack(side="left", padx=4)
        self.save_as_btn.pack(side="left", padx=4)
        ttk.Label(controls, text="Bubble filter").pack(side="left", padx=(12, 2))
        self.bubble_var = tk.StringVar(value=next(k for k, v in ia.BUBBLE_MODES.items() if v == ia.BUBBLE_MODE))
        bubble_box = ttk.Combobox(controls, textvariable=self.bubble_var, values=list(ia.BUBBLE_MODES),
                                  width=34, state="readonly")
        bubble_box.pack(side="left")
        bubble_box.bind("<<ComboboxSelected>>", self.bubble_mode_changed)
        self.prompt_var = tk.StringVar()
        self.prompt = ttk.Label(controls, textvariable=self.prompt_var, font=("TkDefaultFont", 16, "bold"))
        self.prompt.pack(side="left", padx=16)
        self.progress_var = tk.StringVar()
        ttk.Label(controls, textvariable=self.progress_var, foreground=NOTE).pack(side="right", padx=4)

        self.tabs = ttk.Notebook(self.root)
        self.tabs.grid(row=2, column=0, sticky="nsew", padx=4)
        live_tab = ttk.Frame(self.tabs)
        self.tabs.add(live_tab, text="  Live: every input  ")
        self.live_plot = InputsPlot(live_tab)
        self.live_plot.TRACE = dict(zip((label for _n, label in RECORD_INPUTS.values()),
                                        ("#1f5fbf", "#7a3db8", "#1f8a9a", "#2a9d4b", "#888", "#888")))
        self.live_plot.xlabel = "Time (s)"
        self.live_plot.pack(fill="both", expand=True, padx=3, pady=3)
        plots = ttk.Frame(self.tabs)
        self.tabs.add(plots, text="  Processing steps  ")
        self.all_tab = ttk.Frame(self.tabs)
        self.tabs.add(self.all_tab, text="  All plots (after the injection)  ")
        self._build_all_plots(self.all_tab)
        for i in range(3):
            plots.columnconfigure(i % 2, weight=1)
            plots.rowconfigure(i, weight=1)
        specs = [
            ("1  Raw voltage from the ADC", "Voltage (V)", 0.002),
            (f"2  Filtered: {ia.MEDIAN_S:g} s median, {ia.BUBBLE_S:g} s median (bubbles), then "
             f"{ia.SMOOTH_S:g} s running mean (noise)", "Voltage (V)", 0.002),
            ("3  Absorbance  A = log₁₀(I₀ / V),  I₀ = mean of the filtered baseline",
             "Absorbance", 0.005),
            ("4  Dye fraction c from the calibration curve;  shaded area = ∫c dt",
             "Dye fraction", 0.005),
            (f"5  OA flow Q from the pressure sensor ({ia.FLOW_SMOOTH_S:g} s running mean)",
             "Flow (mL/min)", 5.0),
            ("6  Dye flow Q·c;  shaded area = dye volume past the cell", "Dye flow (mL/s)", 0.001),
        ]
        self.plots = []
        for i, (title, ylabel, span) in enumerate(specs):
            frame = ttk.LabelFrame(plots, text=title)
            frame.grid(row=i // 2, column=i % 2, sticky="nsew", **pad)
            plot = TracePlot(frame, ylabel, "", span)
            plot.pack(fill="both", expand=True, padx=3, pady=3)
            self.plots.append(plot)

        result = ttk.LabelFrame(self.root, text="Result (±2σ)")
        result.grid(row=3, column=0, sticky="ew", **pad)
        big = ("TkDefaultFont", 14, "bold")
        self.big_vars = [tk.StringVar() for _ in range(4)]
        for i, var in enumerate(self.big_vars):
            ttk.Label(result, textvariable=var, font=big).grid(row=0, column=i, sticky="w", padx=10, pady=3)
        self.ica_big_var = tk.StringVar()
        ttk.Label(result, textvariable=self.ica_big_var, font=big, foreground="#7a3db8").grid(
            row=1, column=0, columnspan=4, sticky="w", padx=10, pady=3)
        self.detail_var = tk.StringVar()
        ttk.Label(result, textvariable=self.detail_var, justify="left").grid(
            row=3, column=0, columnspan=4, sticky="w", padx=10)
        self.warning_var = tk.StringVar()
        ttk.Label(result, textvariable=self.warning_var, foreground="#b03a2e", justify="left",
                  wraplength=1100).grid(row=4, column=0, columnspan=4, sticky="w", padx=10, pady=(0, 4))

        self.root.rowconfigure(2, weight=1)
        self.root.columnconfigure(0, weight=1)

    def _build_all_plots(self, parent):
        """A scrolling grid of every plot of the finished recording."""
        canvas = tk.Canvas(parent, highlightthickness=0)
        bar = ttk.Scrollbar(parent, orient="vertical", command=canvas.yview)
        inner = ttk.Frame(canvas)
        window = canvas.create_window(0, 0, window=inner, anchor="nw")
        canvas.configure(yscrollcommand=bar.set)
        canvas.pack(side="left", fill="both", expand=True)
        bar.pack(side="right", fill="y")
        inner.bind("<Configure>", lambda _e: canvas.configure(scrollregion=canvas.bbox("all")))
        canvas.bind("<Configure>", lambda e: canvas.itemconfigure(window, width=e.width))

        def wheel(event):
            if str(self.tabs.select()) == str(self.all_tab):
                canvas.yview_scroll(int(-event.delta / 120) or (-1 if event.delta > 0 else 1), "units")
        self.root.bind_all("<MouseWheel>", wheel)

        self.all_specs = [  # key, title, y label, min span
            ("optical", "Optical signal: raw (grey) and filtered", "Voltage (V)", 0.002),
            ("transmission", "Transmission V / I₀", "Transmission (%)", 0.5),
            ("absorbance", "Absorbance A = log₁₀(I₀ / V)", "Absorbance", 0.005),
            ("percent", "Dye concentration (shaded = ∫c dt)", "% straight dye", 0.5),
            ("zoom", "Dye pulse close-up", "% straight dye", 0.5),
            ("cumdye", "Dye past the cell so far, ∫Q·c dt", "Dye (mL)", 0.001),
            ("pressure", "OA pressure sensor: raw (grey) and 1 s mean", "Voltage (V)", 0.002),
            ("flow", "OA flow Q from the pressure sensor", "Flow (mL/min)", 5.0),
            ("flux", "Dye flow Q·c (shaded = dye volume)", "Dye flow (mL/min)", 0.01),
            ("cumint", "∫c dt so far", "∫c dt (s)", 0.001),
            ("ica_percent", "ICA cell: dye concentration (shaded = ∫c dt)", "% straight dye", 0.5),
            ("ica_zoom", "ICA cell: dye pulse close-up", "% straight dye", 0.5),
            ("ica_cum", "ICA cell: dye (or ∫c dt) so far", "", 0.001),
            ("calcurve", "Calibration curve, with this pulse's peak", "Absorbance", 0.005),
            ("flowcal", "Flow calibration line, with this run", "Flow (mL/min)", 5.0),
        ]
        for col, (_n, label) in RECORD_INPUTS.items():
            if col == TEMP_COL:
                self.all_specs += [(f"raw:{col}", f"{label}: raw (grey) and {TEMP_SMOOTH_S:g} s mean", "°C", 0.1),
                                   (f"d:{col}", f"{label}: rate of change ({TEMP_SMOOTH_S:g} s mean)",
                                    "°C per min", 0.01),
                                   (f"x:{col}", f"{label}: change since the start, with the straight-line trend",
                                    "°C", 0.1)]
            elif col == HALL_COL:
                self.all_specs += [(f"raw:{col}", f"{label}: pulse rate", "Pulses/s", 1.0),
                                   (f"d:{col}", f"{label}: rate of change", "Pulses/s per s", 1.0),
                                   (f"x:{col}", f"{label}: total pulses", "Pulses", 1.0)]
            else:
                third = ("absorbance (or OA flow if it's the pressure sensor)", "", 0.005)
                self.all_specs += [(f"raw:{col}", f"{label}: raw (grey) and {DERIV_SMOOTH_S:g} s mean",
                                    "Voltage (V)", 0.002),
                                   (f"d:{col}", f"{label}: rate of change", "V/s", 0.002),
                                   (f"x:{col}", f"{label}: {third[0]}", third[1], third[2])]
        self.all_plots = {}
        cols = 3
        for c in range(cols):
            inner.columnconfigure(c, weight=1, uniform="col")
        for i, (key, title, ylabel, span) in enumerate(self.all_specs):
            frame = ttk.LabelFrame(inner, text=title)
            frame.grid(row=i // cols, column=i % cols, sticky="nsew", padx=4, pady=3)
            plot = TracePlot(frame, ylabel, "Appears after a recording or Analyse saved trace", span, height=230)
            plot.pack(fill="both", expand=True, padx=3, pady=3)
            self.all_plots[key] = plot

    def draw_all(self, res):
        """Every plot of the finished recording, on the All plots tab."""
        P = self.all_plots
        t, cal = res["times"], res["cal"]
        dur = t[-1]
        det = res["detected"]
        s, e = (res["start_index"], res["end_index"]) if det else (None, None)
        spans = [(t[0], t[res["baseline_end"]], BASE_SHADE, "baseline")]
        if det:
            spans.append((t[s], t[e], PULSE_SHADE, "pulse"))
        no_pulse = "No dye pulse found"

        P["optical"].show(dur, [(t, res["volts"], "#c8c8c8"), (t, res["smooth_V"], FILTERED, 2)], spans,
                          [(res["I0_V"], LIMIT, f"I₀ = {res['I0_V']:.4f} V")],
                          note=f"{self.channel_var.get()}, {len(t)} samples at {res['rate_Hz']:.0f} Hz")
        trans = [100 * v / res["I0_V"] for v in res["smooth_V"]]
        P["transmission"].show(dur, [(t, trans, FILTERED, 2)], spans, [(100.0, NOTE, "100 %")],
                               note=f"lowest {min(trans):.1f} %")
        P["absorbance"].show(dur, [(t, res["A"], ABSORB, 2)]
                             + ([(t, res["A_detect"], "#a0521d", 1)] if "A_detect" in res else []), spans,
                             [(0.0, NOTE, ""), (res["threshold_A"], "#a0521d", "detection threshold"),
                              (cal.max_A, LIMIT, "top of calibration")],
                             note=f"baseline noise σA = {res['sigma_base_A']:.5f}")
        pct = [100 * c for c in res["fraction"]]
        fill = (t[s:e + 1], pct[s:e + 1], PULSE_SHADE) if det else None
        P["percent"].show(dur, [(t, pct, FRACTION, 2)], spans[:1], [(0.0, NOTE, "")], fill=fill,
                          note=(f"peak {100 * res['peak_fraction']:.2f} % at {res['peak_time']:.1f} s"
                                if det else no_pulse))
        if det:
            pad_s = max(2.0, 0.3 * (t[e] - t[s]))
            P["zoom"].show(min(dur, t[e] + pad_s), [(t, pct, FRACTION, 2)], [], [(0.0, NOTE, "")],
                           fill=fill, xmin=max(0.0, t[s] - pad_s),
                           note=f"{t[s]:.1f}-{t[e]:.1f} s, lasted {t[e] - t[s]:.1f} s")
        else:
            P["zoom"].show(dur, empty_text=no_pulse)

        def cumulative(values, scale=1.0):
            out, total = [0.0], 0.0
            for i in range(1, len(t)):
                total += 0.5 * (values[i] + values[i - 1]) * (t[i] - t[i - 1]) * scale
                out.append(total)
            return out

        inpulse = [c if det and s <= i <= e else 0.0 for i, c in enumerate(res["fraction"])]
        P["cumint"].show(dur, [(t, cumulative(inpulse), FRACTION, 2)], spans,
                         note=f"∫c dt = {res['integral']:.4f} s" if det else no_pulse)
        flux = res.get("dye_flux")
        if flux:
            fl_in = [f if s <= i <= e else 0.0 for i, f in enumerate(flux)]
            lines = [(res["dye_injected_mL"], LIMIT, f"injected {res['dye_injected_mL']:g} mL")] \
                if res.get("dye_injected_mL") else []
            P["cumdye"].show(dur, [(t, cumulative(fl_in), FLUX, 2)], spans, lines,
                             note=f"total {res['dye_mL']:.4f} mL of straight dye")
            perminute = [60 * f for f in flux]
            P["flux"].show(dur, [(t, perminute, FLUX, 2)], spans[:1], [(0.0, NOTE, "")],
                           fill=(t[s:e + 1], perminute[s:e + 1], PULSE_SHADE),
                           note=f"area = {res['dye_mL']:.4f} mL")
        else:
            why = no_pulse if not det else "Needs a flow (pressure sensor or entered)"
            P["cumdye"].show(dur, empty_text=why)
            P["flux"].show(dur, empty_text=why)

        if "flow_series" in res:
            fc = res["flow_cal"]
            P["pressure"].show(dur, [(t, res["pressure_V"], "#c8c8c8"), (t, res["pressure_smooth_V"], FLOW, 2)],
                               spans, note=f"mean {statistics.fmean(res['pressure_V']):.4f} V")
            raw_q = [fc.flow(v, res["zero_V"]) for v in res["pressure_V"]]
            lines = [(0.0, NOTE, "")]
            if res["flow_source"] == "entered":
                lines.append((res["flow_mL_min"], LIMIT, f"entered {res['flow_mL_min']:g} (used)"))
            P["flow"].show(dur, [(t, raw_q, "#c8c8c8"), (t, res["flow_series"], FLOW, 2)], spans, lines,
                           note=(f"mean over the pulse {res['mean_flow_mL_min']:.1f} mL/min"
                                 if "mean_flow_mL_min" in res
                                 else f"mean {statistics.fmean(res['flow_series']):.1f} mL/min"))
            vs = [fc.v_range[0] - 0.05, fc.v_range[1] + 0.05]
            zero = fc.v0 if res["zero_V"] is None else res["zero_V"]
            run_v = statistics.fmean(res["pressure_smooth_V"])
            line_v = [vs[0] + (vs[1] - vs[0]) * k / 50 for k in range(51)]
            run_q = fc.flow(run_v, zero)
            P["flowcal"].show(vs[1], [(line_v, [fc.flow(v, zero) for v in line_v], FLOW, 2)],
                              [(run_v - 0.004, run_v + 0.004, "#f3b6b0", "this run")],
                              [(run_q, LIMIT, f"{run_q:.0f} mL/min")],
                              xmin=vs[0], xlabel="Pressure sensor (V)",
                              note=f"{fc.describe()};  red: this run, {run_v:.4f} V")
        else:
            for key in ("pressure", "flow", "flowcal"):
                P[key].show(dur, empty_text="No pressure in this trace")

        xs, As = cal.xs, cal.As
        traces = [(xs, As, ABSORB, 2)]
        lines = []
        if det:
            peak_A = res["A"][res["peak_index"]]
            lines = [(peak_A, LIMIT, f"this pulse's peak A = {peak_A:.3f}")]
        P["calcurve"].show(xs[-1], traces, [], lines, xmin=0.0, xlabel="Dye fraction",
                           note=cal.describe())

        inputs = self.trace.get("inputs") or {}
        base_end = res["baseline_end"]
        for col, (_n, label) in RECORD_INPUTS.items():
            vals = inputs.get(col)
            keys = (f"raw:{col}", f"d:{col}", f"x:{col}")
            if not vals or len(vals) != len(t):
                for k in keys:
                    P[k].show(dur, empty_text=f"{label} wasn't recorded in this trace")
                continue
            colour = self.live_plot.TRACE.get(label, "#1f5fbf")
            if col == TEMP_COL:
                self.draw_temperature(P, keys, t, vals, dur, spans, colour)
                continue
            if col == HALL_COL:
                hz = hall_hz(t, vals)
                _sm, d = derivative(t, hz)
                P[keys[0]].show(dur, [(t, hz, colour, 2)], spans,
                                note=f"mean {statistics.fmean(hz):.1f} pulses/s")
                P[keys[1]].show(dur, [(t, d, colour, 2)], spans, [(0.0, NOTE, "")])
                P[keys[2]].show(dur, [(t, [v - vals[0] for v in vals], colour, 2)], spans,
                                note=f"{vals[-1] - vals[0]:.0f} pulses in {dur:.0f} s")
                continue
            sm, d = derivative(t, vals)
            P[keys[0]].show(dur, [(t, vals, "#c8c8c8"), (t, sm, colour, 2)], spans,
                            note=f"mean {statistics.fmean(vals):.4f} V, "
                                 f"range {min(vals):.4f}-{max(vals):.4f} V")
            P[keys[1]].show(dur, [(t, d, colour, 2)], spans, [(0.0, NOTE, "")],
                            note=f"largest rise {max(d):+.4f} V/s, largest fall {min(d):+.4f} V/s")
            if col == self.ica_pressure_col():
                ica = self.ica_flows(vals, self.trace.get("ica_zero_V"))
                if ica:
                    P[keys[2]].show(dur, [(t, ica, colour, 2)], spans, [(0.0, NOTE, "")],
                                    note=f"ICA flow, mean {statistics.fmean(ica):.1f} mL/min (provisional)")
                else:
                    P[keys[2]].show(dur, empty_text="ICA flow needs the ICA pump-off zero (press Zero)")
                continue
            if col == self.pressure_col():
                if "flow_series" in res:
                    P[keys[2]].show(dur, [(t, res["flow_series"], colour, 2)], spans, [(0.0, NOTE, "")])
                else:
                    P[keys[2]].show(dur, empty_text="No flow calibration")
                continue
            i0 = statistics.fmean(sm[:base_end + 1])
            if i0 > 0.05:
                absorb = [math.log10(i0 / max(v, 1e-6)) for v in sm]
                P[keys[2]].show(dur, [(t, absorb, ABSORB, 2)], spans, [(0.0, NOTE, "")],
                                note=f"I₀ = {i0:.4f} V, peak A = {max(absorb):.4f}")
            else:
                P[keys[2]].show(dur, empty_text=f"Reads {i0 * 1000:.0f} mV: dark or not connected")

    def draw_temperature(self, P, keys, t, vals, dur, spans, colour):
        if min(vals) < TEMP_NONE:
            for k in keys:
                P[k].show(dur, empty_text="No DS18B20 answered (-127): check the 4.7 kΩ pull-up and pin 39")
            return
        rate = sample_rate(t)
        sm = ia.moving_average(vals, max(1, round(TEMP_SMOOTH_S * rate)))
        k = max(1, round(TEMP_SMOOTH_S / 2 * rate))
        d = [60 * (sm[min(len(sm) - 1, i + k)] - sm[max(0, i - k)])
             / max(1e-9, t[min(len(t) - 1, i + k)] - t[max(0, i - k)]) for i in range(len(sm))]
        P[keys[0]].show(dur, [(t, vals, "#c8c8c8"), (t, sm, colour, 2)], spans,
                        note=f"mean {statistics.fmean(vals):.2f} °C, range {min(vals):.2f}-{max(vals):.2f} °C")
        P[keys[1]].show(dur, [(t, d, colour, 2)], spans, [(0.0, NOTE, "")])
        # least-squares line: is the pump heating the water?
        mt, mv = statistics.fmean(t), statistics.fmean(vals)
        sxx = sum((x - mt) ** 2 for x in t)
        slope = sum((x - mt) * (v - mv) for x, v in zip(t, vals)) / sxx if sxx else 0.0
        resid = [v - (mv + slope * (x - mt)) for x, v in zip(t, vals)]
        # samples repeat between 0.76 s updates, so count independent readings, not samples
        n_eff = max(3, (t[-1] - t[0]) / 0.76)
        se = (statistics.fmean(r * r for r in resid) / max(1e-12, sxx / len(t) * n_eff)) ** 0.5
        fit = [mv + slope * (x - mt) - vals[0] for x in t]
        P[keys[2]].show(dur, [(t, [v - vals[0] for v in sm], colour, 2), (t, fit, LIMIT, 1)], spans,
                        [(0.0, NOTE, "")],
                        note=f"trend {slope * 600:+.3f} ± {2 * se * 600:.3f} °C per 10 min (±2σ)")

    def refresh_ports(self):
        labels, best = serial_port_choices()
        self.port_box["values"] = labels
        if self.port_var.get() not in labels:
            self.port_var.set(labels[best if best is not None else 0] if labels else "")

    def choose_dir(self):
        folder = filedialog.askdirectory(initialdir=self.dir_var.get())
        if folder:
            self.dir_var.set(folder)

    # ---------- plots ----------

    def clear_plots(self, duration):
        texts = ["Press Record to start", "The filtered voltage appears here as it records",
                 "Absorbance appears here as it records",
                 "The dye fraction is calculated when the recording ends",
                 "The OA flow appears here as it records" if self.pressure_channel() is not None
                 else "No pressure sensor selected: enter the flow by hand",
                 "The dye flow is calculated when the recording ends"]
        for plot, text in zip(self.plots, texts):
            plot.show(duration, empty_text=text)

    def draw_live_inputs(self):
        """Every input, stacked, like the calibration GUI's monitor."""
        n = len(self.live_times)
        cols = {RECORD_INPUTS[c][1]: v[:n] for c, v in self.live_cols.items()}
        n = min([n] + [len(v) for v in cols.values()])
        cols = {k: v[:n] for k, v in cols.items()}
        hall = RECORD_INPUTS[HALL_COL][1]
        if cols.get(hall):
            cols[hall] = hall_hz(self.live_times[:n], cols[hall])
        means = {k: statistics.fmean(v[-50:]) for k, v in cols.items() if v}
        self.live_plot.duration = self.recording["duration"]
        self.live_plot.set_data(self.live_times[:n], cols, means)

    def draw_live(self):
        """Plots 1-3 from the samples received so far."""
        n = len(self.live_volts)
        times, volts = self.live_times[:n], self.live_volts[:n]
        live, rec = self.live, self.recording
        live.update(times, volts)
        dur = rec["duration"]
        base = [(0, rec["baseline"], BASE_SHADE, "baseline")]
        raw_plot, filt_plot, abs_plot, _, flow_plot, _ = self.plots
        raw_plot.show(dur, [(times, volts, RAW)], base)
        press = self.live_press[:n]
        if press and self.flow_cal:
            smooth = ia.moving_average(press, max(1, round(ia.FLOW_SMOOTH_S * RATE_ALL_HZ)))
            flows = [self.flow_cal.flow(v, self.zero_V) for v in smooth]
            traces = [(times, flows, FLOW, 2)]
            note = f"OA now {statistics.fmean(flows[-80:]):.0f} mL/min"
            icol = self.ica_pressure_col()
            ica = self.ica_flows(self.live_cols.get(icol, [])[:n], rec.get("ica_zero_V")) if icol else None
            if ica:
                traces.append((times[:len(ica)], ica, ABSORB, 2))
                note += f",  ICA (purple) {statistics.fmean(ica[-80:]):.0f} mL/min"
            flow_plot.show(dur, traces, base, [(0.0, NOTE, "")], note=note)
        i0_line = [(live.i0, LIMIT, f"I₀ = {live.i0:.4f} V" + ("" if live.i0_final else " (so far)"))] \
            if live.i0 else []
        filt_plot.show(dur, [(times, live.smooth, FILTERED, 2)], base, i0_line)
        if live.A:
            abs_plot.show(dur, [(times[:len(live.A)], live.A, ABSORB, 2)], base, [(0.0, NOTE, "")],
                          note="" if live.i0_final else "I₀ is provisional until the baseline ends")

    def draw_result(self, res):
        """All four plots from the finished analysis, with the baseline and pulse marked."""
        t, cal = res["times"], res["cal"]
        dur = t[-1]
        spans = [(t[0], t[res["baseline_end"]], BASE_SHADE, "baseline")]
        pulse_note = ""
        if res["detected"]:
            s, e = res["start_index"], res["end_index"]
            spans.append((t[s], t[e], PULSE_SHADE, "pulse"))
            pulse_note = f"pulse {t[s]:.1f}-{t[e]:.1f} s"
        raw_plot, filt_plot, abs_plot, frac_plot, flow_plot, flux_plot = self.plots
        raw_plot.show(dur, [(t, res["volts"], RAW)], spans, note=f"{len(t)} samples, {res['rate_Hz']:.0f} Hz")
        if "flow_series" in res:
            fc = res["flow_cal"]
            unsmoothed = [fc.flow(v, res["zero_V"]) for v in res["pressure_V"]]
            lines = [(0.0, NOTE, "")]
            if res["flow_source"] == "entered":
                lines.append((res["flow_mL_min"], LIMIT, f"entered {res['flow_mL_min']:g} mL/min (used)"))
            note = "grey: unsmoothed"
            if "mean_flow_mL_min" in res:
                note += (f",  mean over the pulse {res['mean_flow_mL_min']:.1f} "
                         f"± {2 * res['sd_mean_flow']:.1f} mL/min")
            flow_plot.show(dur, [(t, unsmoothed, "#d6d6d6"), (t, res["flow_series"], FLOW, 2)], spans,
                           lines, note=note)
        elif res["flow_source"] == "entered":
            flow_plot.show(dur, [(t, [res["flow_mL_min"]] * len(t), FLOW, 2)], spans,
                           note="flow entered by hand (no pressure trace)")
        else:
            flow_plot.show(dur, empty_text="No pressure trace and no flow entered")
        if res.get("dye_flux"):
            flux = res["dye_flux"]
            flux_plot.show(dur, [(t, flux, FLUX, 2)], spans[:1], [(0.0, NOTE, "")],
                           fill=(t[s:e + 1], flux[s:e + 1], PULSE_SHADE),
                           note=f"∫Q·c dt = {res['dye_mL']:.4f} mL of straight dye")
        else:
            flux_plot.show(dur, empty_text="Needs a dye pulse and a flow")
        filt_plot.show(dur, [(t, res["volts"], "#d6d6d6"), (t, res["smooth_V"], FILTERED, 2)], spans,
                       [(res["I0_V"], LIMIT, f"I₀ = {res['I0_V']:.4f} V")], note="grey: raw")
        abs_plot.show(dur, [(t, res["A"], ABSORB, 2)], spans,
                      [(0.0, NOTE, ""),
                       (res["threshold_A"], "#a0521d", f"detection threshold {res['threshold_A']:.4f}"),
                       (cal.max_A, LIMIT, f"top of calibration A = {cal.max_A:.3f}")],
                      note=f"baseline noise σA = {res['sigma_base_A']:.5f}")
        fill = None
        note = "no pulse found"
        if res["detected"]:
            fill = (t[s:e + 1], res["fraction"][s:e + 1], PULSE_SHADE)
            note = f"{pulse_note},  ∫c dt = {res['integral']:.4f} s,  peak {res['peak_fraction']:.4f}"
        frac_plot.show(dur, [(t, res["fraction"], FRACTION, 2)], spans[:1],
                       [(cal.max_fraction, LIMIT, f"top of calibration {cal.max_fraction:.3f}")],
                       fill=fill, note=note)

    # ---------- calibration ----------

    def source_changed(self):
        self.load_calibration()
        if self.trace and self.recording is None and self.record_start is None:
            self.analyse()

    def load_calibration(self):
        channel = cal_channel_for(self.channel_var.get(), "A0")
        try:
            self.cal = ia.load_calibration(self.cal_paths, channel)
        except (OSError, ValueError, KeyError) as exc:
            self.cal = None
            self.cal_var.set(f"No calibration for {channel}: {exc}")
            return
        names = ", ".join(self.display_path(p) for p in self.cal.sources)
        self.cal_var.set(f"Calibration {channel}: {self.cal.describe()}. From {names}")

    def load_flow_calibration(self):
        try:
            self.flow_cal = ia.load_flow_calibration(self.flow_cal_paths)
        except (OSError, ValueError, KeyError) as exc:
            self.flow_cal = None
            self.flow_cal_var.set(f"No flow calibration: {exc}")
            return
        names = ", ".join(self.display_path(p) for p in self.flow_cal.sources)
        self.flow_cal_var.set(f"Flow: {self.flow_cal.describe()}. From {names}")
        self.show_zero()

    def choose_flow_calibration(self):
        paths = filedialog.askopenfilenames(
            title="Flow calibration summaries to use", initialdir=str(ia.FLOW_CAL_DIR),
            filetypes=[("Flow calibration summary", f"{ia.FLOW_SUMMARY_STEM}*.csv"), ("CSV files", "*.csv")])
        if paths:
            self.flow_cal_paths = [Path(p) for p in paths]
            self.load_flow_calibration()
            if self.trace:
                self.analyse()

    def show_zero(self):
        if not hasattr(self, "zero_var"):
            return
        cal_zero = f"{self.flow_cal.v0:.4f} V" if self.flow_cal else "?"
        if self.zero_V is None:
            self.zero_var.set(f"Not zeroed this session: using the calibration's zero flow voltage "
                              f"({cal_zero}). With the pump off and the lines full, press Zero.")
        else:
            shift = (f", {self.flow_cal.flow(self.flow_cal.v0, self.zero_V):+.1f} mL/min vs the "
                     f"calibration's zero" if self.flow_cal else "")
            self.zero_var.set(f"OA zero = {self.zero_V:.4f} V (pump off, {self.zero_time:%H:%M}); "
                              f"calibration's zero {cal_zero}{shift}")
        if self.ica_pressure_channel() is not None:
            self.zero_var.set(self.zero_var.get() + (
                "\nICA zero: not measured yet, so no ICA flow (press Zero with the pump off)"
                if self.ica_zero_V is None else f"\nICA zero = {self.ica_zero_V:.4f} V"))

    @staticmethod
    def display_path(path):
        try:
            return str(Path(path).resolve().relative_to(ia.HERE))
        except ValueError:
            return Path(path).name

    def choose_calibration(self):
        paths = filedialog.askopenfilenames(
            title="Calibration summaries to use", initialdir=str(ia.DEFAULT_CAL_DIR),
            filetypes=[("Calibration summary", f"{ia.SUMMARY_STEM}*.csv"), ("CSV files", "*.csv")])
        if paths:
            self.cal_paths = [Path(p) for p in paths]
            self.load_calibration()
            if self.trace:
                self.analyse()

    # ---------- inputs ----------

    def read_inputs(self):
        """The analysis settings, or None after showing what's wrong."""
        def number(var, name, required=False, allow_zero=False):
            text = var.get().strip()
            if not text and not required:
                return None
            try:
                value = float(text)
                if value < 0 or (value == 0 and not allow_zero):
                    raise ValueError
            except ValueError:
                need = "0 or more" if allow_zero else "more than 0"
                raise ValueError(f"{name} must be a number, {need}"
                                 f"{'' if required else ', or left blank'}.") from None
            return value

        try:
            return {
                "injected": number(self.injected_var, "Volume injected"),
                "stock": self.stock_var.get(),
                "stock_fraction": STOCKS[self.stock_var.get()],
                "density": number(self.density_var, "Dye density"),
                "flow": number(self.flow_var, "Flow"),
                "flow_unc": number(self.flow_unc_var, "Flow uncertainty", required=True, allow_zero=True),
                "baseline": number(self.baseline_var, "Baseline", required=True),
            }
        except ValueError as exc:
            messagebox.showerror("Check the inputs", str(exc))
            return None

    # ---------- connection ----------

    def toggle_connection(self):
        if self.ser:
            self.ser.close()
            self.ser = None
            self.conn_status.set("Not connected")
            if self.monitor_stop:
                self.monitor_stop.set()
            self.connect_btn.config(text="Connect")
            self.record_btn.config(state="disabled")
            self.zero_btn.config(state="disabled")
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
            self.firmware = None
            while time.monotonic() - opened < 8:
                line = ser.readline().decode(errors="replace").strip()
                if line.startswith("BOOT"):
                    booted = True
                    self.firmware = line[5:]
                if line == "READY":
                    self.events.put(("connected", ser))
                    return
                if line.startswith("ERR"):
                    raise RuntimeError(line[4:])
                if not line and not pinged and time.monotonic() - opened > 3:
                    ser.write(b"PING\n")  # the board didn't reset on open
                    pinged = True
            raise TimeoutError(no_response_message(port, booted))
        except Exception as exc:
            if ser:
                ser.close()
            self.events.put(("connect_error", str(exc)))

    # ---------- recording ----------

    def start_recording(self):
        inputs = self.read_inputs()
        if inputs is None:
            return
        try:
            duration = float(self.duration_var.get())
            if not inputs["baseline"] + 5 <= duration <= MAX_DURATION_S:
                raise ValueError
        except ValueError:
            messagebox.showerror("Duration", f"Record for at least 5 s longer than the baseline, "
                                             f"up to {MAX_DURATION_S} s.")
            return
        if self.cal is None and not messagebox.askokcancel(
                "No calibration", f"There's no calibration for {self.channel_var.get()}, so the "
                "trace can be recorded and saved but not analysed. Record anyway?"):
            return
        if not trial_label_part(self.aim_var.get()):
            messagebox.showerror("Trial type", "Type the trial type (e.g. expert, OA, junction, ICA, "
                                               "slow OA, bubble) before recording.")
            return
        pch = self.pressure_channel()
        if pch is not None and self.flow_cal is None and not inputs["flow"] and not messagebox.askokcancel(
                "No flow calibration", "There's no flow calibration, so the pressure is recorded "
                "but can't give the flow, and without a flow there's no dye volume. Record anyway?"):
            return

        self.recording = {"channel": self.channel_var.get(), "duration": duration,
                          "cal_channel": cal_channel_for(self.channel_var.get(), "A0"),
                          "baseline": inputs["baseline"], "aim": trial_label_part(self.aim_var.get()), "injected_text": self.injected_var.get().strip(),
                          "folder": Path(self.dir_var.get()), "pressure": pch, "zero_V": self.zero_V,
                          "ica_zero_V": self.ica_zero_V if self.ica_pressure_channel() is not None else None}
        for widget in (self.record_btn, self.connect_btn, self.open_btn, self.reanalyse_btn, self.zero_btn,
                       self.monitor_btn):
            widget.config(state="disabled")
        for var in self.big_vars + [self.detail_var, self.warning_var, self.ica_big_var]:
            var.set("")
        self.live_cols = {col: [] for col in RECORD_INPUTS}
        self.live_times = []
        self.live_volts = self.live_cols[SOURCES[self.channel_var.get()][0]]
        self.live_press = self.live_cols[self.pressure_col()] if pch is not None else []
        self.live = LiveProcessor(inputs["baseline"], RATE_ALL_HZ)
        self.clear_plots(duration)
        self.live_plot.xlabel = "Time (s)"
        self.live_plot.reset(duration, [label for _n, label in RECORD_INPUTS.values()])
        self.tabs.select(0)
        self.record_start = time.monotonic()
        threading.Thread(target=self._record_worker,
                         args=(duration, self.live_times, self.live_cols), daemon=True).start()

    def pressure_channel(self):
        """ADS1115 input of the pressure sensor, or None."""
        return PRESSURE_CHANNELS.get(self.pressure_var.get()) if hasattr(self, "pressure_var") else None

    def ica_pressure_channel(self):
        """ADS1115 input of the ICA pressure sensor, or None (also None if it's the OA one)."""
        if not hasattr(self, "ica_pressure_var"):
            return None
        ch = PRESSURE_CHANNELS.get(self.ica_pressure_var.get())
        return None if ch == self.pressure_channel() else ch

    def ica_pressure_col(self):
        ch = self.ica_pressure_channel()
        return None if ch is None else f"ads_A{ch}_V"

    def ica_flows(self, press, zero_V):
        """Smoothed ICA flow (mL/min) from its pressure voltages, or None if it can't be worked out."""
        if not press or self.flow_cal is None or zero_V is None:
            return None
        smooth = ia.moving_average(press, max(1, round(ia.FLOW_SMOOTH_S * RATE_ALL_HZ)))
        return [self.flow_cal.flow(v, zero_V) for v in smooth]

    def pressure_col(self):
        """Trace column of the pressure sensor, or None."""
        pch = self.pressure_channel()
        return None if pch is None else f"ads_A{pch}_V"

    def _record_worker(self, duration, times, cols):
        try:
            self.ser.reset_input_buffer()
            ms = int(duration * 1000)
            inputs = " ".join(str(n) for n, _label in RECORD_INPUTS.values())
            self.ser.write(f"M {ms} {inputs}\n".encode())
            lists = list(cols.values())
            bad = 0
            started, expected = False, None
            deadline = time.monotonic() + duration + 5
            while expected is None:
                if time.monotonic() > deadline:
                    raise TimeoutError("The Arduino stopped responding during the recording.")
                line = self.ser.readline().decode(errors="replace").strip()
                if not line:
                    continue
                if line.startswith("ERR"):
                    reason = line[4:]
                    if "duration" in reason:
                        reason += (" (the Arduino still has the old 60 s limit: upload "
                                   "calibration_logger.ino again)")
                    if "unknown command" in reason or "channel out of range" in reason:
                        reason += (" (the Arduino has an old calibration_logger: upload "
                                   "calibration_logger.ino again, it should say v5)")
                    raise RuntimeError(f"Arduino: {reason}")
                if line == "START":
                    started = True
                elif line.startswith("END"):
                    expected = int(line.split()[1])
                elif started:
                    parts = line.split(",")
                    if len(parts) != len(lists) + 1:
                        bad = bad + 1
                        if bad >= 20:
                            got, want = len(parts) - 1, len(lists)
                            raise RuntimeError(f"The Arduino sent {got} values per line instead of {want}: it has old firmware. Upload calibration_logger/calibration_logger.ino from the latest pull (it starts with BOOT calibration_logger v5), then reconnect.")
                        continue  # a garbled line
                    values = [float(x) for x in parts[1:]]
                    times.append(int(parts[0]) / 1e6)  # times first, so no list is longer than times
                    for lst, v in zip(lists, values):
                        lst.append(v)
            if len(times) < expected * 0.98:
                raise RuntimeError(f"Received {len(times)} of {expected} samples; the recording "
                                   "was not saved. Try again.")
            n = min(len(lst) for lst in lists)
            self.events.put(("recording_done", (times[:n], {c: v[:n] for c, v in cols.items()})))
        except Exception as exc:
            self.events.put(("recording_error", str(exc)))

    def finish_recording(self, times, cols):
        rec = self.recording
        injected = filename_part(rec["injected_text"]) or "unknown"
        stamp = datetime.now()
        name = f"{rec['cal_channel']}_inject_{injected}mLdye_aim-{rec['aim']}_{stamp:%Y%m%d-%H%M%S}.csv"
        volts = cols[SOURCES[rec["channel"]][0]]
        press = cols[f"ads_A{rec['pressure']}_V"] if rec["pressure"] is not None else None
        # Keep the data in memory first, so a failed save never loses it.
        cols = dict(cols)
        if rec.get("ica_zero_V") is not None:
            cols[ICA_ZERO_COL] = [rec["ica_zero_V"]] * len(times)
        self.trace = {"times": times, "volts": volts, "pressure": press, "ica_zero_V": rec.get("ica_zero_V"),
                      "zero_V": rec["zero_V"], "path": rec["folder"] / name, "inputs": cols}
        self.save_as_btn.config(state="normal")
        path = self.write_trace_somewhere(rec["folder"], name)
        self.trace["path"] = path
        self.progress_var.set(f"Saved {path}")
        self.recording = self.record_start = None  # so changing the source below re-analyses
        if self.channel_var.get() != rec["channel"]:
            self.channel_var.set(rec["channel"])
        else:
            self.analyse()

    def write_trace_somewhere(self, folder, name):
        """Save self.trace to folder/name; if that fails (a locked or read-only folder), to a
        backup folder in the home directory, then the temp folder. Returns the path used."""
        import tempfile
        tr = self.trace
        tried = []
        for f in (Path(folder), Path.home() / "injection_backup", Path(tempfile.gettempdir()) / "injection_backup"):
            try:
                f.mkdir(parents=True, exist_ok=True)
                path = f / name
                ia.write_trace(path, tr["times"], tr["volts"], tr["pressure"], tr["zero_V"], tr["inputs"])
            except OSError as exc:
                tried.append(f"{f}: {exc}")
                continue
            if tried:
                messagebox.showwarning("Saved somewhere else", "Couldn't save to\n" + "\n".join(tried)
                                       + f"\n\nThe recording was saved to:\n{path}")
            return path
        raise OSError("Couldn't save the recording anywhere:\n" + "\n".join(tried)
                      + "\n\nIt's still in memory: don't close the GUI. Use 'Save trace as...'.")

    def save_trace_as(self):
        if not self.trace:
            return
        path = filedialog.asksaveasfilename(title="Save the recording as", defaultextension=".csv",
                                            initialfile=Path(self.trace["path"]).name,
                                            filetypes=[("CSV", "*.csv")])
        if not path:
            return
        try:
            path = self.write_trace_somewhere(Path(path).parent, Path(path).name)
        except OSError as exc:
            messagebox.showerror("Save failed", str(exc))
            return
        self.trace["path"] = path
        self.progress_var.set(f"Saved {path}")

    def end_recording(self):
        self.recording = None
        self.record_start = None
        self.live = None
        self.prompt_var.set("")
        self.record_btn.config(state="normal" if self.ser else "disabled")
        self.zero_btn.config(state="normal" if self.ser else "disabled")
        self.monitor_btn.config(state="normal" if self.ser else "disabled")
        self.connect_btn.config(state="normal")
        self.open_btn.config(state="normal")
        self.reanalyse_btn.config(state="normal" if self.trace else "disabled")

    # ---------- monitor ----------

    def toggle_monitor(self):
        if self.monitor_stop:
            self.monitor_stop.set()
            self.monitor_btn.config(state="disabled", text="Stopping...")
            return
        self.monitor_stop = threading.Event()
        with self.mon_lock:
            self.mon_times, self.mon_cols = [], {col: [] for col in RECORD_INPUTS}
        for widget in (self.record_btn, self.zero_btn, self.connect_btn):
            widget.config(state="disabled")
        self.monitor_btn.config(text="Stop monitor")
        self.live_plot.reset(MONITOR_WINDOW_S, [label for _n, label in RECORD_INPUTS.values()])
        self.tabs.select(0)
        self.progress_var.set("Monitoring (nothing is saved)")
        threading.Thread(target=self._monitor_worker, args=(self.monitor_stop,), daemon=True).start()

    def _monitor_worker(self, stop):
        inputs = " ".join(str(n) for n, _label in RECORD_INPUTS.values())
        cols = list(RECORD_INPUTS)
        base = 0.0
        bad = 0
        try:
            self.ser.reset_input_buffer()
            while not stop.is_set():
                self.ser.write(f"M {MONITOR_CHUNK_MS} {inputs}\n".encode())
                last = base
                deadline = time.monotonic() + MONITOR_CHUNK_MS / 1000 + 5
                while True:
                    if time.monotonic() > deadline:
                        raise TimeoutError("The Arduino stopped responding during monitoring.")
                    line = self.ser.readline().decode(errors="replace").strip()
                    if not line or line == "START":
                        continue
                    if line.startswith("ERR"):
                        reason = line[4:]
                        if "unknown command" in reason or "out of range" in reason:
                            reason += " (upload calibration_logger.ino again, it should say v5)"
                        raise RuntimeError(f"Arduino: {reason}")
                    if line.startswith("END"):
                        break
                    parts = line.split(",")
                    if len(parts) != len(cols) + 1:
                        bad = bad + 1
                        if bad >= 20:
                            got, want = len(parts) - 1, len(cols)
                            raise RuntimeError(f"The Arduino sent {got} values per line instead of {want}: it has old firmware. Upload calibration_logger/calibration_logger.ino from the latest pull (it starts with BOOT calibration_logger v5), then reconnect.")
                        continue
                    try:
                        t = base + int(parts[0]) / 1e6
                        values = [float(x) for x in parts[1:]]
                    except ValueError:
                        continue
                    last = t
                    with self.mon_lock:
                        self.mon_times.append(t)
                        for col, v in zip(cols, values):
                            self.mon_cols[col].append(v)
                base = last + 1 / RATE_ALL_HZ
                with self.mon_lock:  # keep a little more than the window
                    cut = 0
                    while cut < len(self.mon_times) and self.mon_times[cut] < base - MONITOR_WINDOW_S - 2:
                        cut += 1
                    if cut:
                        del self.mon_times[:cut]
                        for lst in self.mon_cols.values():
                            del lst[:cut]
            self.events.put(("monitor_stopped", None))
        except Exception as exc:
            self.events.put(("monitor_stopped", str(exc)))

    def draw_monitor(self):
        with self.mon_lock:
            if not self.mon_times:
                return
            end = self.mon_times[-1]
            start = next((i for i, t in enumerate(self.mon_times) if t >= end - MONITOR_WINDOW_S), 0)
            times = [t - end + MONITOR_WINDOW_S for t in self.mon_times[start:]]
            cols = {c: v[start:] for c, v in self.mon_cols.items()}
        labels = {RECORD_INPUTS[c][1]: v for c, v in cols.items()}
        hall = RECORD_INPUTS[HALL_COL][1]
        if labels.get(hall):
            labels[hall] = hall_hz(times, labels[hall])
        means = {k: statistics.fmean(v[-50:]) for k, v in labels.items() if v}
        self.live_plot.duration = MONITOR_WINDOW_S
        self.live_plot.xlabel = "Last 10 s"
        self.live_plot.set_data(times, labels, means)
        pcol, icol = self.pressure_col(), self.ica_pressure_col()
        text = "Monitoring (nothing is saved)"
        if pcol and self.flow_cal and cols.get(pcol):
            q = self.flow_cal.flow(statistics.fmean(cols[pcol][-53:]), self.zero_V)
            text += f"   OA flow ≈ {q:.0f} mL/min"
        if icol and self.flow_cal and cols.get(icol):
            if self.ica_zero_V is None:
                text += "   ICA flow: press Zero first"
            else:
                q = self.flow_cal.flow(statistics.fmean(cols[icol][-53:]), self.ica_zero_V)
                text += f"   ICA flow ≈ {q:.0f} mL/min"
        self.progress_var.set(text)

    # ---------- pump-off zero ----------

    def start_zero(self):
        pch = self.pressure_channel()
        if pch is None:
            messagebox.showerror("No pressure sensor", "Choose the pressure sensor's input first.")
            return
        if not messagebox.askokcancel(
                "Zero flow", f"Turn the pump OFF and make sure the pressure lines are full and "
                f"still. The pressure is then averaged for {ZERO_S} s. Ready?"):
            return
        self.zeroing = True
        for widget in (self.record_btn, self.connect_btn, self.zero_btn, self.monitor_btn):
            widget.config(state="disabled")
        self.progress_var.set(f"Zeroing: reading the pressure for {ZERO_S} s...")
        chs = [pch] + ([self.ica_pressure_channel()] if self.ica_pressure_channel() is not None else [])
        threading.Thread(target=self._zero_worker, args=(chs,), daemon=True).start()

    def _zero_worker(self, chs):
        try:
            self.ser.reset_input_buffer()
            self.ser.write(f"M {ZERO_S * 1000} {' '.join(map(str, chs))}\n".encode())
            values, started = [], False
            deadline = time.monotonic() + ZERO_S + 5
            while True:
                if time.monotonic() > deadline:
                    raise TimeoutError("The Arduino stopped responding while zeroing.")
                line = self.ser.readline().decode(errors="replace").strip()
                if line.startswith("ERR"):
                    reason = line[4:]
                    if "channel out of range" in reason:
                        reason += (" (the Arduino has the old calibration_logger: upload "
                                   "calibration_logger.ino again)")
                    raise RuntimeError(f"Arduino: {reason}")
                if line == "START":
                    started = True
                elif line.startswith("END"):
                    break
                elif started and line:
                    parts = line.split(",")
                    if len(parts) == len(chs) + 1:
                        values.append([float(x) for x in parts[1:]])
            if len(values) < 10:
                raise RuntimeError("Too few pressure readings came back.")
            stats = [(statistics.fmean(c), statistics.stdev(c)) for c in zip(*values)]
            self.events.put(("zero_done", stats))
        except Exception as exc:
            self.events.put(("zero_error", str(exc)))

    # ---------- analysis ----------

    def choose_trace(self):
        path = filedialog.askopenfilename(title="Injection trace to analyse", initialdir=self.dir_var.get(),
                                          filetypes=[("Trace CSV", "*.csv")])
        if path:
            self.open_trace(Path(path))

    def open_trace(self, path):
        try:
            times, volts, pressure = ia.read_trace(path)
            zero = ia.read_trace_zero(path)
            inputs = ia.read_trace_inputs(path)
            if "pressure_V" in inputs and "ads_A2_V" not in inputs:
                inputs["ads_A2_V"] = inputs["pressure_V"]  # older trace: pressure was on A2
        except (OSError, ValueError, KeyError) as exc:
            messagebox.showerror("Couldn't open the trace", str(exc))
            return
        ica_zero = inputs.get(ICA_ZERO_COL)
        self.trace = {"times": times, "volts": volts, "pressure": pressure, "zero_V": zero, "path": path,
                      "inputs": inputs, "ica_zero_V": ica_zero[0] if ica_zero else None}
        self.reanalyse_btn.config(state="normal")
        self.progress_var.set(f"Opened {path.name}")
        self.analyse()

    def bubble_mode_changed(self, _event=None):
        """Switch the bubble filter used by the analysis (sanity check) and re-analyse."""
        ia.BUBBLE_MODE = ia.BUBBLE_MODES[self.bubble_var.get()]
        if self.trace:
            self.analyse()

    def analyse(self):
        if not self.trace:
            return
        inputs = self.read_inputs()
        if inputs is None:
            return
        if self.cal is None:
            messagebox.showerror("No calibration", self.cal_var.get())
            return
        tr = self.trace
        path = tr["path"]
        volts = (tr.get("inputs") or {}).get(SOURCES[self.channel_var.get()][0], tr["volts"])
        try:
            res = ia.analyze(tr["times"], volts, self.cal, inputs["injected"], inputs["flow"],
                             inputs["flow_unc"] / 100, inputs["baseline"],
                             pressure_V=(tr.get("inputs") or {}).get(self.pressure_col(), tr["pressure"])
                             if self.pressure_col() else None,
                             flow_cal=self.flow_cal, zero_V=tr["zero_V"],
                             stock_fraction=inputs["stock_fraction"])
        except ValueError as exc:
            messagebox.showerror("Couldn't analyse the trace", str(exc))
            return
        res["density"] = inputs["density"]
        if tr["pressure"] is None and not inputs["flow"]:
            res["warnings"].append("This trace has no pressure reading, so enter the flow by hand "
                                   "to get the dye volume.")
        elif tr["pressure"] is not None and self.flow_cal is None and not inputs["flow"]:
            res["warnings"].append(f"No flow calibration ({self.flow_cal_var.get()}), so enter "
                                   "the flow by hand to get the dye volume.")
        if max(volts) < 0.05:
            res["warnings"].append(f"{self.channel_var.get()} reads under 50 mV the whole time: the "
                                   "cell is dark or not on this input. Check the other inputs on the "
                                   "All plots tab and pick the live one as Optical cell.")
        res_ica = self.analyse_ica(tr, inputs)
        self.draw_result(res)
        self.draw_all(res)
        self.draw_ica(res_ica)
        self.show_numbers(res)
        self.show_ica(res, res_ica)
        self.tabs.select(2)
        try:
            self.save_analysis(res, path, inputs)
            if isinstance(res_ica, dict):
                ica_inputs = dict(inputs, flow=res_ica["flow_mL_min"])
                self.save_analysis(res_ica, path, ica_inputs, label=self.ica_var.get(), suffix="_ICA")
        except OSError as exc:
            messagebox.showerror("Couldn't save the analysis", str(exc))

    def analyse_ica(self, tr, inputs):
        """The ICA cell's analysis (dict), or a string saying why there isn't one."""
        source = self.ica_var.get()
        if source == "none":
            return "ICA cell: not analysed (set ICA cell to analyse it)"
        col, cal_channel = SOURCES[source][0], cal_channel_for(source, "A1")
        volts = (tr.get("inputs") or {}).get(col)
        if not volts:
            return f"ICA cell: {source} isn't in this trace"
        if max(volts) < 0.05:
            return f"ICA cell: {source} reads under 50 mV the whole time (dark or not connected)"
        try:
            cal = ia.load_calibration(self.cal_paths, cal_channel)
            text = self.ica_flow_var.get().strip()
            flow = float(text) if text else None
            if flow is not None and flow <= 0:
                raise ValueError("ICA flow must be more than 0, or blank.")
            press, zero = None, None
            icol = self.ica_pressure_col()
            if flow is None and icol and self.flow_cal and tr.get("ica_zero_V") is not None:
                press = (tr.get("inputs") or {}).get(icol)
                zero = tr["ica_zero_V"]
            res = ia.analyze(tr["times"], volts, cal, inputs["injected"], flow, inputs["flow_unc"] / 100,
                             inputs["baseline"], stock_fraction=inputs["stock_fraction"],
                             pressure_V=press, flow_cal=self.flow_cal if press else None, zero_V=zero)
        except (OSError, ValueError, KeyError) as exc:
            return f"ICA cell: couldn't analyse ({exc})"
        res["density"] = inputs["density"]
        if press:
            res["warnings"].append("ICA flow is from the ICA pressure sensor using the OA sensor's "
                                   "calibration slope (provisional).")
        elif flow is None and icol and tr.get("ica_zero_V") is None:
            res["warnings"].append("No ICA pump-off zero saved with this trace, so no ICA flow: enter it "
                                   "by hand, or press Zero before the next recording.")
        return res

    def draw_ica(self, res):
        P = self.all_plots
        if not isinstance(res, dict):
            for key in ("ica_percent", "ica_zoom", "ica_cum"):
                P[key].show(10, empty_text=res)
            return
        t = res["times"]
        dur = t[-1]
        spans = [(t[0], t[res["baseline_end"]], BASE_SHADE, "baseline")]
        pct = [100 * c for c in res["fraction"]]
        if not res["detected"]:
            P["ica_percent"].show(dur, [(t, pct, ABSORB, 2)], spans, [(0.0, NOTE, "")], note="no dye pulse found")
            P["ica_zoom"].show(dur, empty_text="No dye pulse found in the ICA cell")
            P["ica_cum"].show(dur, empty_text="No dye pulse found in the ICA cell")
            return
        s, e = res["start_index"], res["end_index"]
        spans.append((t[s], t[e], PULSE_SHADE, "pulse"))
        fill = (t[s:e + 1], pct[s:e + 1], PULSE_SHADE)
        P["ica_percent"].show(dur, [(t, pct, ABSORB, 2)], spans[:1], [(0.0, NOTE, "")], fill=fill,
                              note=f"peak {100 * res['peak_fraction']:.2f} % at {res['peak_time']:.1f} s")
        pad_s = max(2.0, 0.3 * (t[e] - t[s]))
        P["ica_zoom"].show(min(dur, t[e] + pad_s), [(t, pct, ABSORB, 2)], [], [(0.0, NOTE, "")], fill=fill,
                           xmin=max(0.0, t[s] - pad_s), note=f"{t[s]:.1f}-{t[e]:.1f} s")
        flux = res.get("dye_flux")
        vals = [(f if flux else c) if s <= i <= e else 0.0
                for i, (f, c) in enumerate(zip(flux or res["fraction"], res["fraction"]))]
        cum, total = [0.0], 0.0
        for i in range(1, len(t)):
            total += 0.5 * (vals[i] + vals[i - 1]) * (t[i] - t[i - 1])
            cum.append(total)
        P["ica_cum"].show(dur, [(t, cum, ABSORB, 2)], spans,
                          note=(f"dye past the ICA cell {res['dye_mL']:.4f} mL" if flux
                                else f"∫c dt = {res['integral']:.4f} s (enter the ICA flow for mL)"))

    def show_ica(self, res, ica):
        if not isinstance(ica, dict):
            self.ica_big_var.set(ica)
            return
        if not ica["detected"]:
            self.ica_big_var.set("ICA cell: no dye pulse found")
            return
        text = (f"ICA cell: peak {100 * ica['peak_fraction']:.2f} % dye,  "
                f"∫c dt = {ica['integral']:.3f} ± {2 * ica['sd_integral']:.3f} s")
        if "dye_mL" in ica:
            text += f",  dye past it {ica['dye_mL']:.4f} ± {2 * ica['sd_dye_mL']:.4f} mL"
            if "dye_mL" in res and res.get("dye_injected_mL"):
                both = res["dye_mL"] + ica["dye_mL"]
                text += f",  OA + ICA = {both:.4f} mL = {both / res['dye_injected_mL']:.0%} of injected"
        self.ica_big_var.set(text)
        if ica["warnings"]:
            self.warning_var.set(self.warning_var.get() + "\n" +
                                 "\n".join(f"⚠ ICA: {w}" for w in ica["warnings"]))

    def show_numbers(self, res):
        big = ["No dye pulse found", "", "", ""]
        if res["detected"]:
            if "dye_mL" in res:
                big[0] = f"Dye past cell: {res['dye_mL']:.4f} ± {2 * res['sd_dye_mL']:.4f} mL"
                if res.get("density"):
                    mg = res["dye_mL"] * res["density"] * 1000
                    big[0] += f"  ({mg:.0f} ± {2 * res['sd_dye_mL'] * res['density'] * 1000:.0f} mg)"
            else:
                big[0] = "Needs a flow to get the dye volume"
            if "recovery" in res:
                big[1] = f"Recovery: {res['recovery']:.0%} ± {2 * res['sd_recovery']:.0%}"
            if "mean_flow_mL_min" in res:
                big[2] = f"OA flow: {res['mean_flow_mL_min']:.0f} ± {2 * res['sd_mean_flow']:.0f} mL/min"
            elif res["flow_source"] == "entered":
                big[2] = f"OA flow: {res['flow_mL_min']:g} mL/min (entered)"
            if "implied_flow_mL_min" in res:
                big[3] = (f"Implied flow: {res['implied_flow_mL_min']:.0f} "
                          f"± {2 * res['sd_implied_flow']:.0f} mL/min")
        for var, text in zip(self.big_vars, big):
            var.set(text)
        self.detail_var.set("\n".join(ia.summary_lines(res, warnings=False)))
        self.warning_var.set("\n".join(f"⚠ {w}" for w in res["warnings"]))

    def save_analysis(self, res, trace_path, inputs, label=None, suffix=""):
        stem = trace_path.stem.removesuffix("_processed")
        try:
            ia.write_processed(trace_path.with_name(f"{stem}{suffix}_processed.csv"), res)
        except PermissionError:  # open in Excel: save beside it under a new name
            ia.write_processed(trace_path.with_name(
                f"{stem}{suffix}_processed_{datetime.now():%H%M%S}.csv"), res)
        log = trace_path.parent / LOG_NAME
        new_log = not log.exists()
        t = res["times"]

        def fmt(key, spec=".6f"):
            return format(res[key], spec) if key in res else ""

        try:
            open(log, "a").close()
        except PermissionError:  # open in Excel: use a separate log for now
            log = log.with_name(f"{log.stem}_{datetime.now():%Y%m%d-%H%M%S}.csv")
            new_log = True
        with open(log, "a", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=LOG_FIELDS)
            if new_log:
                writer.writeheader()
            writer.writerow({
                "analysed_at": datetime.now().isoformat(timespec="seconds"),
                "trace": trace_path.name,
                "catheter_aim": trial_label_from_name(trace_path.name),
                "channel": label or self.channel_var.get(),
                "injected_mL": inputs["injected"] or "",
                "stock": inputs["stock"],
                "stock_fraction": f"{inputs['stock_fraction']:.4f}",
                "flow_source": res["flow_source"] or "",
                "flow_mL_min": inputs["flow"] or "",
                "flow_unc_pct": inputs["flow_unc"],
                "pressure_zero_V": "" if res["zero_V"] is None else f"{res['zero_V']:.5f}",
                "mean_flow_mL_min": fmt("mean_flow_mL_min", ".3f"),
                "sd_mean_flow": fmt("sd_mean_flow", ".3f"),
                "baseline_s": inputs["baseline"],
                "I0_V": fmt("I0_V"),
                "sigma_base_A": fmt("sigma_base_A"),
                "pulse_start_s": f"{t[res['start_index']]:.3f}" if res["detected"] else "",
                "pulse_end_s": f"{t[res['end_index']]:.3f}" if res["detected"] else "",
                "peak_fraction": fmt("peak_fraction"),
                "integral_s": fmt("integral"),
                "sd_integral_s": fmt("sd_integral"),
                "dye_mL": fmt("dye_mL"),
                "sd_dye_mL": fmt("sd_dye_mL"),
                "dye_density_g_mL": inputs["density"] or "",
                "dye_mg": f"{res['dye_mL'] * inputs['density'] * 1000:.3f}"
                          if "dye_mL" in res and inputs["density"] else "",
                "recovery": fmt("recovery", ".4f"),
                "sd_recovery": fmt("sd_recovery", ".4f"),
                "implied_flow_mL_min": fmt("implied_flow_mL_min", ".4f"),
                "sd_implied_flow": fmt("sd_implied_flow", ".4f"),
                "above_range": fmt("above_range", ".3f"),
                "calibration_files": "; ".join(self.display_path(p) for p in res["cal"].sources),
                "flow_calibration_files": "; ".join(self.display_path(p) for p in res["flow_cal"].sources)
                                          if "flow_cal" in res else "",
                "warnings": " | ".join(res["warnings"]),
            })

    # ---------- event loop ----------

    def poll_events(self):
        while True:
            try:
                kind, payload = self.events.get_nowait()
            except queue.Empty:
                break
            if kind == "connected":
                self.ser = payload
                fw = getattr(self, "firmware", None) or "firmware version unknown (no reset on connect)"
                if fw.startswith("calibration_logger") and not fw.endswith("v5"):
                    fw += "  ⚠ OLD: upload calibration_logger.ino (v5)"
                self.conn_status.set(f"Connected to {self.ser.port}: {fw}")
                self.connect_btn.config(text="Disconnect", state="normal")
                self.record_btn.config(state="normal")
                self.zero_btn.config(state="normal")
                self.monitor_btn.config(state="normal")
            elif kind == "connect_error":
                self.conn_status.set("Not connected")
                self.connect_btn.config(state="normal")
                messagebox.showerror("Connection failed", payload)
            elif kind == "recording_done":
                try:
                    self.finish_recording(*payload)
                except OSError as exc:
                    self.progress_var.set("Save failed")
                    messagebox.showerror("Save failed", str(exc))
                self.end_recording()
            elif kind == "recording_error":
                self.progress_var.set("Recording failed")
                self.end_recording()
                messagebox.showerror("Recording failed", payload)
            elif kind == "monitor_stopped":
                self.monitor_stop = None
                self.live_plot.xlabel = "Time (s)"
                self.monitor_btn.config(text="Monitor")
                self.end_recording()
                self.progress_var.set("Monitor stopped" if payload is None else "Monitor failed")
                if payload:
                    messagebox.showerror("Monitor stopped", payload)
            elif kind in ("zero_done", "zero_error"):
                self.zeroing = False
                self.end_recording()
                if kind == "zero_error":
                    self.progress_var.set("Zero failed")
                    messagebox.showerror("Zero failed", payload)
                else:
                    (mean, sd), *ica = payload
                    self.zero_V, self.zero_time = mean, datetime.now()
                    text = f"Zeroed: OA {mean:.4f} V (noise {sd * 1000:.1f} mV)"
                    if ica:
                        self.ica_zero_V = ica[0][0]
                        text += f", ICA {ica[0][0]:.4f} V (noise {ica[0][1] * 1000:.1f} mV)"
                    self.progress_var.set(text)
                    self.show_zero()

        if self.monitor_stop is not None and not self.monitor_stop.is_set():
            self.plot_tick = (self.plot_tick + 1) % 3
            if self.plot_tick == 0 and self.tabs.index(self.tabs.select()) == 0:
                self.draw_monitor()

        if self.record_start is not None:
            rec = self.recording
            elapsed = min(time.monotonic() - self.record_start, rec["duration"])
            inject_at = rec["baseline"] + INJECT_DELAY_S
            if elapsed < inject_at:
                self.prompt_var.set(f"Baseline: don't inject yet ({inject_at - elapsed:.1f} s)")
                self.prompt.config(foreground=NOTE)
            elif elapsed < inject_at + 5:
                self.prompt_var.set("INJECT NOW")
                self.prompt.config(foreground="#d0661c")
            else:
                self.prompt_var.set("Wait for the dye to wash out")
                self.prompt.config(foreground=NOTE)
            self.progress_var.set(f"Recording... {elapsed:.0f} / {rec['duration']:g} s")
            # Redraw at ~7 Hz, but a long recording's redraw gets slow, so never spend more
            # than about a fifth of the time drawing (keeps the window responsive).
            now = time.monotonic()
            if now >= getattr(self, "next_draw", 0.0) and self.live_times:
                tab = self.tabs.index(self.tabs.select())
                if tab == 0:
                    self.draw_live_inputs()
                elif tab == 1 and self.live_volts:
                    self.draw_live()
                self.next_draw = now + max(0.15, 5 * (time.monotonic() - now))

        self.root.after(50, self.poll_events)

    def on_close(self):
        if self.monitor_stop:
            self.monitor_stop.set()
        if self.ser:
            self.ser.close()
        self.root.destroy()


if __name__ == "__main__":
    root = tk.Tk()
    root.geometry("1400x1000")
    InjectionApp(root)
    root.mainloop()
