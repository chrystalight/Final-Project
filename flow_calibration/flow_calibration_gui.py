"""Calibrate the flow loop's three sensors at once, against timed volume collection.

Sensors (all on the logging Mega, see flow_logger/flow_logger.ino):
  ICA pressure   analog sensor on ADS1115 A2 (volts)
  OA pressure    DFRobot SEN0343 I2C differential sensor, +/-500 Pa (Pa, not zeroed)
  Inlet flow     Hall-effect flow sensor on pin 2 (pulses, shown as pulses/s)

1. Upload flow_logger/flow_logger.ino to the logging Mega.
2. Close the Serial Monitor and the other GUIs, then: python flow_calibration_gui.py
3. Set the pump (from the other Arduino) and wait for the traces to settle.
4. Put a container under the outlet and press Start recording at the same
   moment. Recording stops on its own after "Stop after" seconds (0 = press Stop).
5. Type how many mL you collected. Each trial gives a flow
   Q = volume / time, the mean of each sensor, and the Hall sensor's pulses per mL.
   A trial with the pump off and 0 mL collected gives the zero-flow offsets.

The calibration plot shows any sensor against Q with a least-squares line.
Double-click a trial to leave it out of the fit (or put it back).

Each trial's samples go to flow_data/flow_<label>_<time>.csv and a row is added
to this session's flow_data/flow_calibration_summary_<time>.csv.
"Load summary..." brings back an earlier session and adds new trials to it.

Requires: pip install pyserial
"""

import csv
import math
import queue
import statistics
import threading
import tkinter as tk
from bisect import bisect_left
from collections import deque
from datetime import datetime
from pathlib import Path
from tkinter import filedialog, messagebox, simpledialog, ttk

import serial
import serial.tools.list_ports

BAUD = 115200
HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "flow_data"
WINDOWS_S = ("5", "10", "30", "60")
BUFFER_S = 70          # seconds of history kept for the plot
STATS_S = 1.0          # window for the live readout
HZ_WINDOW_S = 1.0      # Hall frequency = pulses in the last second
POLL_MS = 50

SENSORS = [  # key, plot label, unit for the readout
    ("ica", "ICA pressure (V)", "V"),
    ("oa", "OA pressure (Pa)", "Pa"),
    ("hz", "Inlet flow, Hall (pulses/s)", "Hz"),
]
COLOURS = {"ica": "#1f5fbf", "oa": "#7a3db8", "hz": "#2a9d4b"}
SUMMARY_FIELDS = [
    "recorded_at", "label", "duration_s", "collected_mL", "flow_mL_min",
    "ica_mean_V", "ica_std_V", "oa_mean_Pa", "oa_std_Pa",
    "hall_pulses", "hall_Hz", "hall_pulses_per_mL", "n_samples", "file",
]
ARDUINO_VIDS = {0x2341, 0x2A03, 0x1A86, 0x10C4}
ARDUINO_WORDS = ("arduino", "ch340", "ch341", "usb serial", "usb-serial", "cp210")


# ---------- helpers ----------

def port_choices():
    """Port labels like "COM5  (Arduino Mega 2560)", likely Arduinos first."""
    ports = serial.tools.list_ports.comports()

    def is_arduino(p):
        return p.vid in ARDUINO_VIDS or any(w in (p.description or "").lower() for w in ARDUINO_WORDS)

    ports = sorted(ports, key=lambda p: (not is_arduino(p), p.device))
    labels = [f"{p.device}  ({p.description})" if p.description and p.description != p.device
              else p.device for p in ports]
    return labels, (0 if ports and is_arduino(ports[0]) else None)


def parse_float(text):
    return float("nan") if text.strip().lower() == "nan" else float(text)


def finite(values):
    return [v for v in values if not math.isnan(v)]


def mean_std(values):
    vals = finite(values)
    if not vals:
        return float("nan"), float("nan")
    return statistics.fmean(vals), (statistics.stdev(vals) if len(vals) > 1 else 0.0)


def hall_hz(ts, pulses, window=HZ_WINDOW_S):
    """Pulses per second over the preceding `window` seconds, for every sample."""
    out, j = [], 0
    for i, t in enumerate(ts):
        while ts[j] < t - window:
            j += 1
        out.append((pulses[i] - pulses[j]) / (t - ts[j]) if t > ts[j] else float("nan"))
    return out


def linear_fit(xs, ys):
    n = len(xs)
    if n < 2:
        return None
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        return None
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    fit = {"n": n, "slope": slope, "intercept": my - slope * mx}
    if n >= 3:
        sse = sum((y - (slope * x + fit["intercept"])) ** 2 for x, y in zip(xs, ys))
        sst = sum((y - my) ** 2 for y in ys)
        fit["r2"] = 1 - sse / sst if sst > 0 else 1.0
        fit["S"] = math.sqrt(sse / (n - 2))
    return fit


def fmt(v, digits):
    return "-" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:.{digits}f}"


def nice_ticks(lo, hi, target=5):
    raw = (hi - lo) / target
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 5, 10) if m * mag >= raw)
    decimals = max(0, -math.floor(math.log10(step)))
    first = math.ceil(lo / step) * step
    count = int((hi - first) / step + 1e-9) + 1
    return [first + i * step for i in range(count)], decimals


def draw_axes(c, box, xlo, xhi, ylo, yhi, xlabel, ylabel):
    """Framed plot area inside box=(x0, y0, x1, y1). Returns (xmap, ymap)."""
    x0, y0, x1, y1 = box
    c.create_rectangle(x0, y0, x1, y1, outline="#999")

    def xmap(x):
        return x0 + (x - xlo) / (xhi - xlo) * (x1 - x0)

    def ymap(y):
        return y1 - (y - ylo) / (yhi - ylo) * (y1 - y0)

    ticks, d = nice_ticks(xlo, xhi, 6)
    for x in ticks:
        c.create_line(xmap(x), y1, xmap(x), y1 + 4, fill="#666")
        c.create_text(xmap(x), y1 + 5, text=f"{x:.{d}f}", anchor="n", fill="#333")
    ticks, d = nice_ticks(ylo, yhi, 4)
    for y in ticks:
        c.create_line(x0, ymap(y), x1, ymap(y), fill="#eee")
        c.create_text(x0 - 5, ymap(y), text=f"{y:.{d}f}", anchor="e", fill="#333")
    if xlabel:
        c.create_text((x0 + x1) / 2, y1 + 20, text=xlabel, anchor="n", fill="#333")
    c.create_text(x0 - 62, (y0 + y1) / 2, text=ylabel, angle=90, fill="#333")
    return xmap, ymap


def padded_range(values, min_span):
    lo, hi = min(values), max(values)
    if hi - lo < min_span:
        mid = (hi + lo) / 2
        lo, hi = mid - min_span / 2, mid + min_span / 2
    pad = (hi - lo) * 0.08
    return lo - pad, hi + pad


# ---------- serial ----------

class Reader(threading.Thread):
    """Reads "<t_us>,<ica_V>,<oa_Pa>,<pulses>" lines and posts them to a queue."""

    def __init__(self, port, out):
        super().__init__(daemon=True)
        self.ser = serial.Serial(port, BAUD, timeout=0.5)  # opening resets the Mega
        self.out = out
        self.stopping = threading.Event()

    def run(self):
        last_us, wraps = None, 0
        pending = b""
        while not self.stopping.is_set():
            try:
                line = self.ser.readline()
            except Exception as exc:  # unplugged, port closed, ...
                self.out.put(("error", str(exc)))
                break
            if not line.endswith(b"\n"):  # timed out part way through a line: wait for the rest
                pending += line
                continue
            line, pending = pending + line, b""
            text = line.decode("ascii", "replace").strip()
            if not text:
                continue
            parts = text.split(",")
            if len(parts) == 4:
                try:
                    us = int(parts[0])
                    sample = (parse_float(parts[1]), parse_float(parts[2]), int(parts[3]))
                except ValueError:
                    continue
                if last_us is not None and us < last_us:
                    wraps += 1  # micros() rolls over every ~71 min
                last_us = us
                self.out.put(("sample", (us + wraps * 2 ** 32) / 1e6) + sample)
            else:
                if text.startswith("BOOT"):
                    last_us, wraps = None, 0  # board restarted
                self.out.put(("status", text))
        try:
            self.ser.close()
        except Exception:
            pass

    def stop(self):
        self.stopping.set()


# ---------- plots ----------

class LivePlot(tk.Canvas):
    """The three sensors stacked, scrolling."""

    MIN_SPAN = {"ica": 0.002, "oa": 0.5, "hz": 1.0}

    def __init__(self, parent):
        super().__init__(parent, background="white", highlightthickness=0, width=620, height=420)

    def draw(self, ts, series, window_s, rec_start):
        self.delete("all")
        w, h = self.winfo_width(), self.winfo_height()
        if w < 150 or h < 150:
            return
        if not ts:
            self.create_text(w / 2, h / 2, text="Connect to start streaming", fill="#888")
            return
        thi = ts[-1]
        tlo = thi - window_s
        start = bisect_left(ts, tlo)
        ts = ts[start:]
        n = len(SENSORS)
        panel_h = (h - 34) / n
        for i, (key, label, _) in enumerate(SENSORS):
            box = (78, 8 + i * panel_h, w - 12, 8 + (i + 1) * panel_h - 16)
            values = series[key][start:]
            good = finite(values)
            last = i == n - 1
            if not good:
                xmap, _ = draw_axes(self, box, tlo, thi, 0, 1, "time (s)" if last else "", label)
                self.create_text((box[0] + box[2]) / 2, (box[1] + box[3]) / 2, fill="#999",
                                 text="no readings (nan)")
                continue
            lo, hi = padded_range(good, self.MIN_SPAN[key])
            xmap, ymap = draw_axes(self, box, tlo, thi, lo, hi, "time (s)" if last else "", label)
            if rec_start is not None and rec_start < thi:
                self.create_rectangle(max(box[0], xmap(rec_start)), box[1], box[2], box[3],
                                      fill="#fde2e2", outline="")
            self.draw_trace(ts, values, xmap, ymap, COLOURS[key])

    def draw_trace(self, ts, values, xmap, ymap, colour):
        """One min/max pair per pixel column; gaps where readings are nan."""
        cols = {}
        for t, v in zip(ts, values):
            if math.isnan(v):
                continue
            px = int(xmap(t))
            lo_hi = cols.get(px)
            if lo_hi is None:
                cols[px] = [v, v]
            else:
                lo_hi[0], lo_hi[1] = min(lo_hi[0], v), max(lo_hi[1], v)
        coords = []
        for px in sorted(cols):
            lo, hi = cols[px]
            coords += [px, ymap(lo), px, ymap(hi)]
        if len(coords) == 4:
            coords += coords[-2:]
        if coords:
            self.create_line(*coords, fill=colour)


class CalibrationPlot(tk.Canvas):
    """One sensor's trial means against the collected flow, with a fitted line."""

    def __init__(self, parent):
        super().__init__(parent, background="white", highlightthickness=0, width=420, height=320)
        self.points, self.fit, self.ylabel, self.colour = [], None, "", "#1f5fbf"
        self.bind("<Configure>", lambda _e: self.redraw())

    def set_data(self, points, fit, ylabel, colour):
        """points: (flow, value, included)"""
        self.points, self.fit, self.ylabel, self.colour = points, fit, ylabel, colour
        self.redraw()

    def redraw(self):
        self.delete("all")
        w, h = self.winfo_width(), self.winfo_height()
        if w < 150 or h < 120:
            return
        if not self.points:
            self.create_text(w / 2, h / 2, width=w - 40, justify="center", fill="#888",
                             text="Record trials and enter the volume collected to build "
                                  "the calibration")
            return
        xs = [p[0] for p in self.points]
        ys = [p[1] for p in self.points]
        xlo, xhi = 0.0, max(max(xs) * 1.1, 1.0)
        ylo, yhi = padded_range(ys, 1e-6 + 0.05 * max(abs(v) for v in ys))
        xmap, ymap = draw_axes(self, (78, 10, w - 14, h - 44), xlo, xhi, ylo, yhi,
                               "Flow (mL/min) from collected volume", self.ylabel)
        if self.fit:
            m, b = self.fit["slope"], self.fit["intercept"]
            self.create_line(xmap(xlo), ymap(m * xlo + b), xmap(xhi), ymap(m * xhi + b),
                             fill="#d0661c", width=2)
        for x, y, used in self.points:
            px, py = xmap(x), ymap(y)
            self.create_oval(px - 4, py - 4, px + 4, py + 4, outline=self.colour if used else "#9a9a9a",
                             fill=self.colour if used else "white")


# ---------- app ----------

class FlowApp(ttk.Frame):
    def __init__(self, root):
        super().__init__(root, padding=8)
        self.root = root
        self.queue = queue.Queue()
        self.reader = None
        keep = BUFFER_S * 100
        self.ts = deque(maxlen=keep)
        self.buf = {"ica": deque(maxlen=keep), "oa": deque(maxlen=keep), "pulses": deque(maxlen=keep)}
        self.recording = None   # {"t": [], "ica": [], "oa": [], "pulses": []} while recording
        self.rec_start = None
        self.trials = []        # dicts with the summary fields plus "included"
        self.summary = DATA_DIR / f"flow_calibration_summary_{datetime.now():%Y%m%d-%H%M%S}.csv"
        self._build_ui()
        self.refresh_ports()
        root.protocol("WM_DELETE_WINDOW", self.on_close)
        self.after(POLL_MS, self.poll)

    def _build_ui(self):
        top = ttk.Frame(self)
        top.grid(row=0, column=0, columnspan=2, sticky="ew")
        ttk.Label(top, text="Port").pack(side="left")
        self.port_var = tk.StringVar()
        self.port_box = ttk.Combobox(top, textvariable=self.port_var, width=30, state="readonly")
        self.port_box.pack(side="left", padx=4)
        ttk.Button(top, text="Refresh", command=self.refresh_ports).pack(side="left")
        self.connect_btn = ttk.Button(top, text="Connect", command=self.toggle_connect)
        self.connect_btn.pack(side="left", padx=(4, 16))
        ttk.Label(top, text="Show last").pack(side="left")
        self.window_var = tk.StringVar(value="10")
        ttk.Combobox(top, textvariable=self.window_var, values=WINDOWS_S, width=4,
                     state="readonly").pack(side="left", padx=4)
        ttk.Label(top, text="s").pack(side="left")
        self.status_var = tk.StringVar(value="Not connected")
        ttk.Label(top, textvariable=self.status_var, foreground="#555").pack(side="left", padx=16)
        self.devices_var = tk.StringVar()
        ttk.Label(self, textvariable=self.devices_var, foreground="#555", justify="left").grid(
            row=1, column=0, columnspan=2, sticky="w", pady=(4, 0))

        live = ttk.LabelFrame(self, text="Live")
        live.grid(row=2, column=0, sticky="nsew", padx=(0, 6), pady=6)
        self.plot = LivePlot(live)
        self.plot.pack(fill="both", expand=True, padx=4, pady=4)
        self.readout_var = tk.StringVar(value="Last 1 s: -")
        ttk.Label(live, textvariable=self.readout_var, font=("Consolas", 11)).pack(anchor="w", padx=6, pady=(0, 4))

        cal = ttk.LabelFrame(self, text="Calibration")
        cal.grid(row=2, column=1, sticky="nsew", pady=6)
        pick = ttk.Frame(cal)
        pick.pack(anchor="w", padx=6, pady=(4, 0))
        ttk.Label(pick, text="Sensor").pack(side="left")
        self.cal_var = tk.StringVar(value=SENSORS[0][1])
        box = ttk.Combobox(pick, textvariable=self.cal_var, values=[s[1] for s in SENSORS],
                           width=26, state="readonly")
        box.pack(side="left", padx=4)
        box.bind("<<ComboboxSelected>>", lambda _e: self.refresh_calibration())
        self.cal_plot = CalibrationPlot(cal)
        self.cal_plot.pack(fill="both", expand=True, padx=4, pady=4)
        self.fit_var = tk.StringVar()
        ttk.Label(cal, textvariable=self.fit_var, wraplength=430, justify="left").pack(
            anchor="w", padx=6, pady=(0, 4))

        rec = ttk.LabelFrame(self, text="Trial")
        rec.grid(row=3, column=0, columnspan=2, sticky="ew")
        ttk.Label(rec, text="Label (e.g. pump 40%)").pack(side="left", padx=(6, 2), pady=6)
        self.label_var = tk.StringVar()
        ttk.Entry(rec, textvariable=self.label_var, width=16).pack(side="left", padx=4)
        ttk.Label(rec, text="Stop after (s, 0 = manual)").pack(side="left", padx=(12, 2))
        self.duration_var = tk.StringVar(value="30")
        ttk.Spinbox(rec, textvariable=self.duration_var, from_=0, to=600, increment=5,
                    width=6).pack(side="left", padx=4)
        self.rec_btn = ttk.Button(rec, text="Start recording", command=self.toggle_record, state="disabled")
        self.rec_btn.pack(side="left", padx=12)
        self.rec_var = tk.StringVar()
        ttk.Label(rec, textvariable=self.rec_var).pack(side="left", padx=6)
        ttk.Button(rec, text="Load summary...", command=self.load_summary).pack(side="right", padx=6)

        cols = ("use", "time", "label", "dur", "vol", "flow", "ica", "oa", "hz", "ppml")
        heads = ("Fit", "Recorded", "Label", "Time (s)", "Volume (mL)", "Flow (mL/min)",
                 "ICA (V)", "OA (Pa)", "Hall (Hz)", "Pulses/mL")
        table_box = ttk.Frame(self)
        table_box.grid(row=4, column=0, columnspan=2, sticky="nsew", pady=(6, 0))
        self.table = ttk.Treeview(table_box, columns=cols, show="headings", height=6)
        for col, head in zip(cols, heads):
            self.table.heading(col, text=head)
            self.table.column(col, width=40 if col == "use" else 95, anchor="center")
        self.table.column("time", width=120)
        self.table.column("label", width=120)
        self.table.pack(side="left", fill="both", expand=True)
        scroll = ttk.Scrollbar(table_box, orient="vertical", command=self.table.yview)
        scroll.pack(side="right", fill="y")
        self.table.configure(yscrollcommand=scroll.set)
        self.table.bind("<Double-1>", self.toggle_trial)

        self.columnconfigure(0, weight=3)
        self.columnconfigure(1, weight=2)
        self.rowconfigure(2, weight=3)
        self.rowconfigure(4, weight=1)
        self.refresh_calibration()

    # ---------- connection ----------

    def refresh_ports(self):
        labels, best = port_choices()
        self.port_box["values"] = labels
        if self.port_var.get() not in labels:
            self.port_var.set(labels[best if best is not None else 0] if labels else "")

    def toggle_connect(self):
        if self.reader:
            self.disconnect()
            return
        port = self.port_var.get().split()[0] if self.port_var.get().strip() else ""
        if not port:
            messagebox.showerror("No port", "Plug in the logging Arduino and press Refresh.")
            return
        try:
            self.reader = Reader(port, self.queue)
        except (serial.SerialException, OSError) as exc:
            messagebox.showerror("Can't open port",
                                 f"{exc}\n\nIs the Serial Monitor or another GUI still open?")
            return
        self.reader.start()
        self.clear_buffers()
        self.devices_var.set("")
        self.connect_btn["text"] = "Disconnect"
        self.status_var.set(f"Connected to {port}, waiting for the board to start...")
        self.after(6000, self.check_started)

    def check_started(self):
        if not (self.reader and not self.ts and str(self.rec_btn["state"]) == "disabled"):
            return
        lines = [line for line in self.devices_var.get().split("\n") if line]
        if lines:  # it started, then stopped part way through
            self.status_var.set(f"The board froze during startup, after: \"{lines[-1]}\". "
                                "Check that step's wiring, then reconnect.")
        else:
            self.status_var.set("No data yet. Is flow_logger.ino uploaded to this board, "
                                "and is this the logging Arduino's port (not the pump's)?")

    def disconnect(self):
        if self.recording is not None:
            self.stop_recording()
        if self.reader:
            self.reader.stop()
            self.reader = None
        self.connect_btn["text"] = "Connect"
        self.rec_btn["state"] = "disabled"
        self.status_var.set("Not connected")

    def clear_buffers(self):
        self.ts.clear()
        for b in self.buf.values():
            b.clear()

    # ---------- recording ----------

    def toggle_record(self):
        if self.recording is None:
            self.recording = {"t": [], "ica": [], "oa": [], "pulses": []}
            self.rec_start = None
            self.rec_btn["text"] = "Stop"
            self.rec_var.set("Recording... start collecting now")
        else:
            self.stop_recording()

    def stop_recording(self, now=False):
        """Stop recording. The volume prompt runs from the event loop (not from inside
        poll), unless now=True, which is for closing the window."""
        rec, self.recording, self.rec_start = self.recording, None, None
        self.rec_btn["text"] = "Start recording"
        if now:
            self.finish_recording(rec)
        else:
            self.after_idle(self.finish_recording, rec)

    def finish_recording(self, rec):
        if not rec or len(rec["t"]) < 2:
            self.rec_var.set("Nothing recorded")
            return
        self.root.bell()
        self.rec_var.set("Stopped: enter the volume you collected")
        duration = rec["t"][-1] - rec["t"][0]
        volume = simpledialog.askfloat(
            "Collected volume",
            f"Stop collecting now.\n\nHow many mL did you collect in the {duration:.1f} s recording?\n"
            "(0 for a pump-off baseline; Cancel if you didn't collect any.)",
            parent=self.root, minvalue=0.0)
        try:
            trial = self.save_trial(rec, duration, volume)
        except OSError as exc:
            messagebox.showerror("Save failed", str(exc))
            self.rec_var.set("Save failed")
            return
        self.add_trial(trial)
        self.refresh_calibration()
        flow = f"{trial['flow_mL_min']:.2f} mL/min" if trial["flow_mL_min"] is not None else "no volume"
        self.rec_var.set(f"Saved {trial['file']}  ({flow})")

    def save_trial(self, rec, duration, volume):
        DATA_DIR.mkdir(exist_ok=True)
        stamp = datetime.now()
        label = self.label_var.get().strip()
        safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in label)
        name = f"flow_{safe}_{stamp:%Y%m%d-%H%M%S}.csv" if safe else f"flow_{stamp:%Y%m%d-%H%M%S}.csv"
        t0, p0 = rec["t"][0], rec["pulses"][0]
        with open(DATA_DIR / name, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["time_s", "ica_V", "oa_Pa", "hall_pulses"])
            for t, ica, oa, p in zip(rec["t"], rec["ica"], rec["oa"], rec["pulses"]):
                w.writerow([f"{t - t0:.6f}", "nan" if math.isnan(ica) else f"{ica:.5f}",
                            "nan" if math.isnan(oa) else f"{oa:.3f}", p - p0])

        ica_m, ica_s = mean_std(rec["ica"])
        oa_m, oa_s = mean_std(rec["oa"])
        pulses = rec["pulses"][-1] - p0
        flow = volume / duration * 60 if volume is not None and duration > 0 else None
        trial = {
            "recorded_at": stamp.isoformat(timespec="seconds"), "label": label,
            "duration_s": duration, "collected_mL": volume, "flow_mL_min": flow,
            "ica_mean_V": ica_m, "ica_std_V": ica_s, "oa_mean_Pa": oa_m, "oa_std_Pa": oa_s,
            "hall_pulses": pulses, "hall_Hz": pulses / duration if duration > 0 else float("nan"),
            "hall_pulses_per_mL": pulses / volume if volume else None,
            "n_samples": len(rec["t"]), "file": name, "included": True,
        }
        new = not self.summary.exists()
        with open(self.summary, "a", newline="") as f:
            w = csv.DictWriter(f, fieldnames=SUMMARY_FIELDS, extrasaction="ignore")
            if new:
                w.writeheader()
            w.writerow({k: ("" if v is None or (isinstance(v, float) and math.isnan(v)) else
                            (f"{v:.6g}" if isinstance(v, float) else v)) for k, v in trial.items()})
        return trial

    # ---------- trials + calibration ----------

    def add_trial(self, tr):
        self.trials.append(tr)
        iid = self.table.insert("", 0, values=self.row_values(tr))
        tr["iid"] = iid

    @staticmethod
    def row_values(tr):
        return ("✓" if tr["included"] else "✗", tr["recorded_at"].replace("T", " ")[5:], tr["label"],
                fmt(tr["duration_s"], 1), fmt(tr["collected_mL"], 2), fmt(tr["flow_mL_min"], 2),
                fmt(tr["ica_mean_V"], 4), fmt(tr["oa_mean_Pa"], 2), fmt(tr["hall_Hz"], 2),
                fmt(tr["hall_pulses_per_mL"], 2))

    def toggle_trial(self, _event=None):
        for iid in self.table.selection():
            tr = next((t for t in self.trials if t.get("iid") == iid), None)
            if tr:
                tr["included"] = not tr["included"]
                self.table.item(iid, values=self.row_values(tr))
        self.refresh_calibration()

    def refresh_calibration(self):
        key, label = next((k, lab) for k, lab, _ in SENSORS if lab == self.cal_var.get())
        field = {"ica": "ica_mean_V", "oa": "oa_mean_Pa", "hz": "hall_Hz"}[key]
        points = [(t["flow_mL_min"], t[field], t["included"]) for t in self.trials
                  if t["flow_mL_min"] is not None and t[field] is not None and not math.isnan(t[field])]
        used = [(x, y) for x, y, inc in points if inc]
        fit = linear_fit([x for x, _ in used], [y for _, y in used])
        self.cal_plot.set_data(points, fit, label, COLOURS[key])
        if not fit:
            self.fit_var.set(f"{len(used)} trial(s) with a volume: need 2 at different flows for a line.")
            return
        text = (f"{label} = {fit['slope']:.5g} × flow (mL/min) {fit['intercept']:+.5g}    n = {fit['n']}")
        if "r2" in fit:
            text += f"    R² = {fit['r2']:.4f}    S = {fit['S']:.4g}"
        if key == "hz":
            ppml = [t["hall_pulses_per_mL"] for t in self.trials
                    if t["included"] and t["hall_pulses_per_mL"] and t["hall_pulses"] > 0]
            if ppml:
                text += f"\nHall sensor: {statistics.fmean(ppml):.2f} pulses per mL on average"
                if len(ppml) > 1:
                    text += f" (SD {statistics.stdev(ppml):.2f}, n = {len(ppml)})"
        self.fit_var.set(text)

    def load_summary(self):
        if self.recording is not None:
            messagebox.showinfo("Recording", "Stop the recording first.")
            return
        path = filedialog.askopenfilename(
            title="Load a flow calibration summary", initialdir=DATA_DIR if DATA_DIR.is_dir() else HERE,
            filetypes=[("Flow calibration summary", "flow_calibration_summary*.csv"), ("CSV", "*.csv")])
        if not path:
            return

        def num(text):
            return float(text) if text not in ("", None) else None

        try:
            with open(path, newline="") as f:
                rows = list(csv.DictReader(f))
            trials = []
            for r in rows:
                tr = {k: r.get(k, "") for k in SUMMARY_FIELDS}
                for k in SUMMARY_FIELDS:
                    if k not in ("recorded_at", "label", "file"):
                        tr[k] = num(tr[k])
                tr["ica_mean_V"] = tr["ica_mean_V"] if tr["ica_mean_V"] is not None else float("nan")
                tr["oa_mean_Pa"] = tr["oa_mean_Pa"] if tr["oa_mean_Pa"] is not None else float("nan")
                tr["hall_Hz"] = tr["hall_Hz"] if tr["hall_Hz"] is not None else float("nan")
                tr["hall_pulses"] = tr["hall_pulses"] or 0
                tr["included"] = True
                trials.append(tr)
        except (OSError, ValueError, KeyError) as exc:
            messagebox.showerror("Couldn't load", str(exc))
            return
        self.table.delete(*self.table.get_children())
        self.trials = []
        for tr in trials:
            self.add_trial(tr)
        self.summary = Path(path)
        self.refresh_calibration()
        self.rec_var.set(f"Loaded {len(trials)} trials; new trials will be added to {self.summary.name}")

    # ---------- main loop ----------

    def poll(self):
        """Runs every POLL_MS. Always reschedules itself, so one bad update can't
        freeze the live view; the error shows in the status line instead."""
        try:
            self.update_view()
        except Exception as exc:
            import traceback
            traceback.print_exc()
            self.status_var.set(f"GUI error (the live view keeps going): {exc!r}")
        finally:
            self.after(POLL_MS, self.poll)

    def update_view(self):
        while True:
            try:
                item = self.queue.get_nowait()
            except queue.Empty:
                break
            kind = item[0]
            if kind == "sample":
                _, t, ica, oa, pulses = item
                self.ts.append(t)
                self.buf["ica"].append(ica)
                self.buf["oa"].append(oa)
                self.buf["pulses"].append(pulses)
                if str(self.rec_btn["state"]) == "disabled" and self.reader:
                    self.rec_btn["state"] = "normal"  # streaming even if READY was missed
                    self.status_var.set(f"Streaming from {self.port_var.get().split()[0]}")
                if self.recording is not None:
                    if self.rec_start is None:
                        self.rec_start = t
                    for k, v in (("t", t), ("ica", ica), ("oa", oa), ("pulses", pulses)):
                        self.recording[k].append(v)
            elif kind == "status":
                self.handle_status(item[1])
            elif kind == "error":
                self.disconnect()
                self.status_var.set(f"Serial error: {item[1]}")

        ts = list(self.ts)
        if ts:
            series = {"ica": list(self.buf["ica"]), "oa": list(self.buf["oa"])}
            series["hz"] = hall_hz(ts, list(self.buf["pulses"]))
            recent = bisect_left(ts, ts[-1] - STATS_S)
            parts = []
            for key, _, unit in SENSORS:
                m, s = mean_std(series[key][recent:])
                if key == "ica":
                    parts.append(f"ICA {fmt(m, 4)} V ± {fmt(s * 1000, 2)} mV")
                elif key == "oa":
                    parts.append(f"OA {fmt(m, 2)} ± {fmt(s, 2)} Pa")
                else:
                    parts.append(f"Hall {fmt(series['hz'][-1], 1)} Hz")
            self.readout_var.set("Last 1 s:  " + "    ".join(parts))
            if self.recording is not None and self.rec_start is not None:
                elapsed = ts[-1] - self.rec_start
                self.rec_var.set(f"Recording... {elapsed:.1f} s  (collecting)")
                try:
                    limit = float(self.duration_var.get())
                except ValueError:
                    limit = 0
                if limit > 0 and elapsed >= limit:
                    self.stop_recording()
            self.plot.draw(ts, series, float(self.window_var.get()), self.rec_start)
        else:
            self.plot.draw([], {}, 10, None)

    def handle_status(self, text):
        if text.startswith("BOOT"):
            self.clear_buffers()
            self.devices_var.set("Board started: " + text[5:])
        elif text.startswith(("I2C", "INFO", "WARN")):
            if text.startswith("I2C"):
                text = "I2C devices found: " + text[4:]
            elif text.startswith("INFO"):
                text = text[5:]
            # A newer message about the same sensor replaces the older one.
            topic = text.split(":")[0].replace("WARN ", "")
            lines = [line for line in self.devices_var.get().split("\n")
                     if line and line.split(":")[0].replace("WARN ", "") != topic]
            self.devices_var.set("\n".join(lines + [text]))
        elif text == "READY":
            # Startup went fine: keep what was found, drop the step-by-step progress.
            lines = [line for line in self.devices_var.get().split("\n")
                     if line and not line.startswith("Board started") and not line.endswith("...")]
            self.devices_var.set("\n".join(lines))
            self.status_var.set(f"Streaming from {self.port_var.get().split()[0]}")
            self.rec_btn["state"] = "normal"
        elif text.startswith("ERR"):
            self.status_var.set(text)

    def on_close(self):
        if self.recording is not None and len(self.recording["t"]) > 1:
            if messagebox.askyesno("Recording", "Save the recording in progress?"):
                self.stop_recording(now=True)
        if self.reader:
            self.reader.stop()
        self.root.destroy()


def main():
    root = tk.Tk()
    root.title("Flow sensor calibration (ICA pressure, OA pressure, inlet Hall flow)")
    root.geometry("1150x860")
    FlowApp(root).pack(fill="both", expand=True)
    root.mainloop()


if __name__ == "__main__":
    main()
