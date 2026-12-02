"""Demo GUI: a simple, always-on view of the SimOne sensors for the live demo.

  1. Ready check: pump running, each branch primed (pump ripple on its pressure sensor),
     each optical cell lit and free of bubbles.
  2. Benchmark: an expert's injection sets the maximum allowed ICA reflux (and records the
     conditions it was set under). Save it, or load a saved one.
  3. Live monitoring: the optical baseline (I0) is re-taken every 5 s while nothing is happening;
     an injection is detected when the OA or ICA absorbance rises well above its baseline noise.
  4. Verdict for each injection: catheter position (aimed at the OA / at both / advanced past
     the OA) and quality against the benchmark (ICA reflux within the expert's).
  5. Conditions: temperature and flows compared with the benchmark's (flags drift).

Same Arduino firmware and wiring as injection_gui.py (calibration_logger.ino, "M" command):
  ADS A0 = ICA cell, A1 = OA cell, A2 = OA pressure, A3 = ICA pressure, 99 = Hall, 98 = tank temp.
Close the injection GUI first (it holds the serial port).
No hardware? "Replay a recording..." plays a saved trace through the same pipeline in real time
(make one with make_replay.py: a good OA injection, then a poor one).
    python demo_gui.py
"""
import collections
import csv
import json
import math
import queue
import statistics
import threading
import time
import tkinter as tk
from datetime import datetime
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import serial
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

import injection_analysis as ia
from calibration_gui import BAUD, no_response_message, port_device, serial_port_choices

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "demo_data"
BENCH_DEFAULT = HERE / "demo_benchmark.json"

INPUTS = [("ica_cell", 0), ("oa_cell", 1), ("oa_p", 2), ("ica_p", 3), ("hall", 99), ("temp", 98)]
CHUNK_MS = 1000           # stream in back-to-back 1 s chunks
RATE_HZ = 37.0            # pass rate with all six inputs
KEEP_S = 120              # seconds of history kept in memory

# Readiness
PUMP_ON_ML_MIN = 20       # inlet flow above this = pump running
RIPPLE_PRIMED_V = 0.040   # pressure-sensor ripple (sd over 5 s) above this = liquid-coupled branch
CELL_DARK_V = 0.09        # cell baseline below this = air in the cell (or the gain resistor is off)
BUBBLE_JUMP = 1.25        # a reading 25% brighter than the 2 s running median is a bubble spike
BUBBLE_FRAC = 0.08        # bubbles flagged when more than 8% of the last 5 s are spikes

# Live absorbance and detection
BASELINE_EVERY_S = 5.0    # re-take I0 every 5 s while idle
K_SIGMA = 5.0             # detection: absorbance above K_SIGMA x baseline noise ...
A_MIN = {"oa": 0.004, "ica": 0.010}   # ... and above this floor
HOLD_S = 1.0              # ... for at least this long
PRE_S, MIN_S, MAX_S, QUIET_S = 3.0, 15.0, 45.0, 3.0   # injection window
OA_HIT_A = 0.036          # no benchmark yet: OA peak above this = dye reached the OA (22 labelled trials)
OA_HIT_FRAC = 1 / 3       # with a benchmark: a hit needs at least 1/3 of the expert's OA peak
                          # (22 trials: misses reached at most 0.21x the expert, hits at least 0.50x)

# Conditions (vs the benchmark)
TOL_T, TOL_HALL, TOL_FLOW = 1.0, 0.05, 0.10
V0_DEFAULT = 2.455        # pressure sensors' pump-off zero (2 Dec); "Zero pressure" re-takes it
SLOPE = ia.load_flow_calibration(ia.default_flow_calibration_paths()).slope
T_CAL = ia.FLOW_CAL_TEMP_C
K_HALL = 0.764            # Hall pulses/s per mL/min

GOOD, BAD, WARN, MUTED = "#1e7b3a", "#b03a2e", "#b7791f", "#555555"


def mu(T):
    return 2.414e-5 * 10 ** (247.8 / (T + 273.15 - 140.0))


def odd(n):
    n = max(1, int(round(n)))
    return n if n % 2 else n + 1


def absorbance(i0, volts):
    i0 = max(i0, 1e-6)
    return [math.log10(i0 / max(v, 1e-6)) for v in volts]


def live_filter(volts):
    """The live display filter of injection_gui: 0.1 s median, then 0.5 s mean."""
    v = ia.median_filter(list(volts), odd(ia.MEDIAN_S * RATE_HZ))
    return ia.moving_average(v, max(1, round(ia.SMOOTH_S * RATE_HZ)))


class DemoApp:
    def __init__(self, root):
        self.root = root
        root.title("SimOne demo")
        self.ser = None
        self.stop = None
        self.events = queue.Queue()
        self.lock = threading.Lock()
        self.buf = {k: collections.deque() for k in ["t"] + [n for n, _ in INPUTS]}
        self.v0 = {"oa": V0_DEFAULT, "ica": V0_DEFAULT}
        self.base = None          # {"t", "I0": {oa, ica}, "sigma": {oa, ica}}
        self.state = "idle"
        self.inj = None
        self.above_since = None
        self.armed_benchmark = False
        self.bench = None
        self.n_inj = 0
        self.replaying = False
        self._build()
        self.refresh_ports()
        root.after(100, self.poll)

    # ---------- layout ----------
    def _build(self):
        big = ("Segoe UI", 13)
        top = ttk.Frame(self.root, padding=8)
        top.pack(fill="x")
        ttk.Label(top, text="Port").pack(side="left")
        self.port_var = tk.StringVar()
        self.port_box = ttk.Combobox(top, textvariable=self.port_var, width=34, state="readonly")
        self.port_box.pack(side="left", padx=4)
        ttk.Button(top, text="Refresh", command=self.refresh_ports).pack(side="left")
        self.conn_btn = ttk.Button(top, text="Connect and start", command=self.toggle)
        self.conn_btn.pack(side="left", padx=6)
        ttk.Button(top, text="Zero pressure (pump off)", command=self.zero_pressure).pack(side="left", padx=6)
        self.replay_btn = ttk.Button(top, text="Replay a recording...", command=self.replay)
        self.replay_btn.pack(side="left", padx=(12, 2))
        self.speed_var = tk.StringVar(value="1x")
        ttk.Combobox(top, textvariable=self.speed_var, values=("1x", "2x", "4x"), width=4,
                     state="readonly").pack(side="left")
        # Display only: detection, the verdict and the ready check always use the filtered signals.
        self.filter_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(top, text="Filter the plot (median + mean)", variable=self.filter_var).pack(side="left", padx=6)
        self.conn_var = tk.StringVar(value="Not connected")
        ttk.Label(top, textvariable=self.conn_var, foreground=MUTED).pack(side="left", padx=8)

        body = ttk.Frame(self.root, padding=8)
        body.pack(fill="both", expand=True)
        left = ttk.Frame(body)
        left.pack(side="left", fill="y")

        ready = ttk.LabelFrame(left, text="1 · Ready check", padding=8)
        ready.pack(fill="x")
        self.ready_overall = tk.Label(ready, text="—", font=("Segoe UI", 16, "bold"))
        self.ready_overall.pack(anchor="w")
        self.checks = {}
        for key, label in (("pump", "Pump running"), ("oa_primed", "OA branch primed"),
                           ("ica_primed", "ICA branch primed"), ("oa_cell", "OA cell"),
                           ("ica_cell", "ICA cell")):
            row = ttk.Frame(ready)
            row.pack(fill="x", pady=1)
            ttk.Label(row, text=label, width=18, font=big).pack(side="left")
            lab = tk.Label(row, text="—", font=big, anchor="w")
            lab.pack(side="left", fill="x")
            self.checks[key] = lab

        bench = ttk.LabelFrame(left, text="2 · Benchmark (expert injection)", padding=8)
        bench.pack(fill="x", pady=8)
        self.bench_var = tk.StringVar(value="No benchmark set")
        tk.Label(bench, textvariable=self.bench_var, font=big, justify="left", anchor="w").pack(fill="x")
        brow = ttk.Frame(bench)
        brow.pack(fill="x", pady=4)
        self.arm_btn = ttk.Button(brow, text="Set from next injection", command=self.arm_benchmark)
        self.arm_btn.pack(side="left")
        ttk.Button(brow, text="Load...", command=lambda: self.load_benchmark()).pack(side="left", padx=4)
        ttk.Button(brow, text="Save as...", command=self.save_benchmark).pack(side="left")

        cond = ttk.LabelFrame(left, text="Conditions vs benchmark", padding=8)
        cond.pack(fill="x")
        self.cond_lab = tk.Label(cond, text="—", font=big, justify="left", anchor="w")
        self.cond_lab.pack(fill="x")
        self.live_var = tk.StringVar(value="")
        tk.Label(cond, textvariable=self.live_var, font=("Segoe UI", 11), fg=MUTED, justify="left",
                 anchor="w").pack(fill="x")

        right = ttk.Frame(body)
        right.pack(side="left", fill="both", expand=True, padx=(10, 0))
        verdict = ttk.LabelFrame(right, text="3 · Live injection monitor", padding=8)
        verdict.pack(fill="x")
        self.state_var = tk.StringVar(value="Waiting for data")
        tk.Label(verdict, textvariable=self.state_var, font=big, fg=MUTED, anchor="w").pack(fill="x")
        self.pos_lab = tk.Label(verdict, text="", font=("Segoe UI", 20, "bold"), anchor="w")
        self.pos_lab.pack(fill="x")
        self.qual_lab = tk.Label(verdict, text="", font=("Segoe UI", 20, "bold"), anchor="w")
        self.qual_lab.pack(fill="x")
        self.detail_var = tk.StringVar(value="")
        tk.Label(verdict, textvariable=self.detail_var, font=big, anchor="w", justify="left").pack(fill="x")

        self.fig = Figure(figsize=(7.5, 4.2), dpi=100)
        self.ax_oa = self.fig.add_subplot(211)
        self.ax_ica = self.fig.add_subplot(212, sharex=self.ax_oa)
        for ax, lab in ((self.ax_oa, "OA cell output (V)"), (self.ax_ica, "ICA cell output (V)")):
            ax.set_ylabel(lab)
            ax.grid(alpha=0.3)
        self.ax_ica.set_xlabel("seconds ago")
        self.lines = {"oa": self.ax_oa.plot([], [], color="#1f8a9a", lw=2)[0],
                      "ica": self.ax_ica.plot([], [], color="#7a3db8", lw=2)[0]}
        # grey: baseline I0; red dashed: detection level; green dotted: the expert's reflux limit
        self.base_lines = {"oa": self.ax_oa.axhline(float("nan"), color="0.5", lw=1),
                           "ica": self.ax_ica.axhline(float("nan"), color="0.5", lw=1)}
        self.thr_lines = {"oa": self.ax_oa.axhline(float("nan"), color=BAD, ls="--", lw=1),
                          "ica": self.ax_ica.axhline(float("nan"), color=BAD, ls="--", lw=1)}
        self.lim_line = self.ax_ica.axhline(float("nan"), color=GOOD, ls=":", lw=1.5)
        self.fig.tight_layout()
        self.canvas = FigureCanvasTkAgg(self.fig, master=right)
        self.canvas.get_tk_widget().pack(fill="both", expand=True, pady=(8, 0))

    # ---------- serial ----------
    def refresh_ports(self):
        labels, best = serial_port_choices()
        self.port_box["values"] = labels
        if self.port_var.get() not in labels:
            self.port_var.set(labels[best if best is not None else 0] if labels else "")

    def toggle(self):
        if self.ser:
            self.stop.set()
            return
        port = port_device(self.port_var.get())
        if not port:
            messagebox.showerror("No port", "Select the Arduino's serial port.")
            return
        self.conn_btn.config(state="disabled")
        self.conn_var.set(f"Connecting to {port} (the board resets, ~2 s)...")
        threading.Thread(target=self._connect, args=(port,), daemon=True).start()

    def _connect(self, port):
        ser = None
        try:
            ser = serial.Serial(port, BAUD, timeout=0.5)
            opened, pinged, booted = time.monotonic(), False, False
            while time.monotonic() - opened < 8:
                line = ser.readline().decode(errors="replace").strip()
                if line.startswith("BOOT"):
                    booted = True
                if line == "READY":
                    self.events.put(("connected", ser))
                    return
                if not line and not pinged and time.monotonic() - opened > 3:
                    ser.write(b"PING\n")
                    pinged = True
            raise TimeoutError(no_response_message(port, booted))
        except Exception as exc:
            if ser:
                ser.close()
            self.events.put(("error", str(exc)))

    def _stream(self, stop):
        inputs = " ".join(str(n) for _, n in INPUTS)
        names = [n for n, _ in INPUTS]
        base, bad = 0.0, 0
        try:
            self.ser.reset_input_buffer()
            while not stop.is_set():
                self.ser.write(f"M {CHUNK_MS} {inputs}\n".encode())
                last = base
                deadline = time.monotonic() + CHUNK_MS / 1000 + 5
                while True:
                    if time.monotonic() > deadline:
                        raise TimeoutError("The Arduino stopped responding.")
                    line = self.ser.readline().decode(errors="replace").strip()
                    if not line or line == "START":
                        continue
                    if line.startswith("ERR"):
                        raise RuntimeError(f"Arduino: {line[4:]}")
                    if line.startswith("END"):
                        break
                    parts = line.split(",")
                    if len(parts) != len(names) + 1:
                        bad += 1
                        if bad > 20:
                            raise RuntimeError("The Arduino sent the wrong number of values: old firmware? "
                                               "Upload calibration_logger.ino (v5).")
                        continue
                    try:
                        t = base + int(parts[0]) / 1e6
                        vals = [float(x) for x in parts[1:]]
                    except ValueError:
                        continue
                    last = t
                    with self.lock:
                        self.buf["t"].append(t)
                        for n, v in zip(names, vals):
                            self.buf[n].append(v)
                        while self.buf["t"] and self.buf["t"][0] < t - KEEP_S:
                            for d in self.buf.values():
                                d.popleft()
                base = last + 1 / RATE_HZ
            self.events.put(("stopped", None))
        except Exception as exc:
            self.events.put(("stopped", str(exc)))

    # ---------- replay (no hardware) ----------
    def replay(self):
        if self.replaying:
            self.stop.set()
            return
        if self.ser:
            messagebox.showinfo("Replay", "Stop streaming from the Arduino first.")
            return
        path = filedialog.askopenfilename(initialdir=HERE / "replay", title="Recording to replay",
                                          filetypes=[("Recordings", "*.csv")])
        if not path:
            return
        try:
            rows = list(csv.DictReader(open(path, newline="")))
            cols = {"ica_cell": "ads_A0_V", "oa_cell": "ads_A1_V", "oa_p": "ads_A2_V", "ica_p": "ads_A3_V",
                    "hall": "hall_pulses", "temp": "tank_temp_C"}
            missing = [c for c in ["time_s"] + list(cols.values()) if c not in rows[0]]
            if missing:
                raise ValueError("missing columns: " + ", ".join(missing))
            data = [(float(r["time_s"]), {k: float(r[c]) if r[c] else float("nan") for k, c in cols.items()})
                    for r in rows]
            for key, col in (("oa", "pressure_zero_V"), ("ica", "ica_pressure_zero_V")):
                if rows[0].get(col):
                    self.v0[key] = float(rows[0][col])     # the recording's own pump-off zero
        except Exception as exc:
            messagebox.showerror("Replay", f"Couldn't read {path}: {exc}")
            return
        with self.lock:
            for d in self.buf.values():
                d.clear()
        self.base, self.state, self.inj, self.above_since = None, "idle", None, None
        self.pos_lab.config(text="")
        self.qual_lab.config(text="")
        self.detail_var.set("")
        self.replaying = True
        self.stop = threading.Event()
        speed = float(self.speed_var.get().rstrip("x"))
        self.replay_btn.config(text="Stop replay")
        self.conn_btn.config(state="disabled")
        self.conn_var.set(f"Replaying {Path(path).name} at {speed:g}x")
        threading.Thread(target=self._replay, args=(data, speed, self.stop), daemon=True).start()

    def _replay(self, data, speed, stop):
        """Feed the recording into the buffer at its own pace (divided by speed)."""
        names = [n for n, _ in INPUTS]
        t0, start = data[0][0], time.monotonic()
        for t, vals in data:
            if stop.is_set():
                break
            wait = (t - t0) / speed - (time.monotonic() - start)
            if wait > 0:
                time.sleep(wait)
            with self.lock:
                self.buf["t"].append(t)
                for n in names:
                    self.buf[n].append(vals[n])
                while self.buf["t"] and self.buf["t"][0] < t - KEEP_S:
                    for d in self.buf.values():
                        d.popleft()
        self.events.put(("stopped", None))

    # ---------- data access ----------
    def window(self, seconds):
        """The last `seconds` of every input, as lists."""
        with self.lock:
            if not self.buf["t"]:
                return None
            t_end = self.buf["t"][-1]
            i = next((k for k, t in enumerate(self.buf["t"]) if t >= t_end - seconds), 0)
            return {n: list(d)[i:] for n, d in self.buf.items()}

    def since(self, t0):
        with self.lock:
            i = next((k for k, t in enumerate(self.buf["t"]) if t >= t0), len(self.buf["t"]))
            return {n: list(d)[i:] for n, d in self.buf.items()}

    @staticmethod
    def flows(w):
        """Hall, OA and ICA flows (mL/min) and temperature over a window; pressure flows are
        temperature-corrected (dP = R mu(T) Q)."""
        t = w["t"]
        dt = t[-1] - t[0] if len(t) > 1 else 0
        hall = (w["hall"][-1] - w["hall"][0]) / dt / K_HALL if dt > 0 else float("nan")
        temps = [x for x in w["temp"] if x > -100]
        T = statistics.median(temps) if temps else float("nan")
        corr = mu(T_CAL) / mu(T) if temps else 1.0
        return hall, T, corr

    # ---------- main loop ----------
    def poll(self):
        try:
            while True:
                kind, arg = self.events.get_nowait()
                if kind == "connected":
                    self.ser = arg
                    self.stop = threading.Event()
                    threading.Thread(target=self._stream, args=(self.stop,), daemon=True).start()
                    self.conn_btn.config(text="Stop", state="normal")
                    self.conn_var.set("Streaming")
                elif kind == "error":
                    self.conn_btn.config(state="normal")
                    self.conn_var.set("Not connected")
                    messagebox.showerror("Connection", arg)
                elif kind == "stopped":
                    if self.replaying:
                        self.replaying = False
                        self.replay_btn.config(text="Replay a recording...")
                        self.conn_btn.config(state="normal")
                        self.conn_var.set("Replay finished" + (f" ({arg})" if arg else ""))
                        continue
                    if self.ser:
                        self.ser.close()
                    self.ser = None
                    self.conn_btn.config(text="Connect and start", state="normal")
                    self.conn_var.set("Not connected" + (f" ({arg})" if arg else ""))
        except queue.Empty:
            pass
        try:
            self.tick()
        except Exception as exc:  # keep the demo alive; show what went wrong
            self.state_var.set(f"Processing error: {exc}")
        self.root.after(250, self.poll)

    def tick(self):
        w = self.window(5.0)
        if not w or len(w["t"]) < RATE_HZ * 3:
            return
        self.update_ready(w)
        self.update_conditions(w)
        self.update_injection()
        self.draw()

    # ---------- 1. ready check ----------
    def update_ready(self, w):
        hall, T, _ = self.flows(w)
        ok = {}
        ok["pump"] = hall > PUMP_ON_ML_MIN
        self.set_check("pump", ok["pump"], f"{hall:.0f} mL/min" if ok["pump"] else f"no flow ({hall:.0f} mL/min)")
        for k, col in (("oa", "oa_p"), ("ica", "ica_p")):
            rip = statistics.pstdev(w[col])
            ok[k + "_primed"] = ok["pump"] and rip > RIPPLE_PRIMED_V
            msg = ("yes" if ok[k + "_primed"] else "air in the line?" if ok["pump"] else "pump off") + \
                  f"  (ripple {rip * 1000:.0f} mV)"
            self.set_check(k + "_primed", ok[k + "_primed"], msg)
        for k, col in (("oa", "oa_cell"), ("ica", "ica_cell")):
            v = w[col]
            base = statistics.median(v)
            med = ia.median_filter(v, odd(2.0 * RATE_HZ))
            bubbles = sum(1 for a, m in zip(v, med) if a > BUBBLE_JUMP * m) / len(v)
            if base < CELL_DARK_V:
                ok[k + "_cell"], msg = False, f"dark ({base * 1000:.0f} mV): air in the cell, or gain resistor off"
            elif bubbles > BUBBLE_FRAC:
                ok[k + "_cell"], msg = False, f"bubbles ({bubbles:.0%} of readings): clear the cell"
            else:
                ok[k + "_cell"], msg = True, f"clear ({base:.2f} V)"
            self.set_check(k + "_cell", ok[k + "_cell"], msg)
        ready = all(ok.values())
        self.ready_overall.config(text="READY TO INJECT" if ready else "NOT READY", fg=GOOD if ready else BAD)

    def set_check(self, key, good, text):
        self.checks[key].config(text=("✓ " if good else "✗ ") + text, fg=GOOD if good else BAD)

    # ---------- 2. benchmark ----------
    def arm_benchmark(self):
        self.armed_benchmark = True
        self.arm_btn.config(text="Armed: inject now")
        self.state_var.set("Benchmark armed: the next injection sets the standard")

    def set_benchmark(self, res):
        self.bench = {k: res[k] for k in ("oa_peak", "ica_reflux", "temp_C", "hall", "oa_flow", "ica_flow")}
        self.bench["set_at"] = datetime.now().isoformat(timespec="seconds")
        self.save_benchmark(BENCH_DEFAULT, quiet=True)
        self.show_benchmark()

    def show_benchmark(self):
        b = self.bench
        if not b:
            self.bench_var.set("No benchmark set")
            return
        self.bench_var.set(f"Max ICA reflux: {b['ica_reflux']:.4f} A\n"
                           f"Expert OA peak: {b['oa_peak']:.3f} A (a hit needs {OA_HIT_FRAC * b['oa_peak']:.3f})\n"
                           f"Set {b['set_at'].replace('T', ' ')} at {b['temp_C']:.1f} °C, {b['hall']:.0f} mL/min")

    def save_benchmark(self, path=None, quiet=False):
        if not self.bench:
            if not quiet:
                messagebox.showinfo("Benchmark", "No benchmark to save yet.")
            return
        path = path or filedialog.asksaveasfilename(defaultextension=".json", initialfile="demo_benchmark.json",
                                                    filetypes=[("Benchmark", "*.json")])
        if path:
            Path(path).write_text(json.dumps(self.bench, indent=2))

    def load_benchmark(self, path=None, quiet=False):
        path = path or filedialog.askopenfilename(filetypes=[("Benchmark", "*.json")])
        if not path:
            return
        try:
            self.bench = json.loads(Path(path).read_text())
            self.show_benchmark()
        except Exception as exc:
            if not quiet:
                messagebox.showerror("Benchmark", f"Couldn't read {path}: {exc}")

    # ---------- conditions ----------
    def zero_pressure(self):
        w = self.window(5.0)
        if not w:
            messagebox.showinfo("Zero", "Start streaming first.")
            return
        if not messagebox.askokcancel("Zero pressure", "Pump OFF and lines full? The last 5 s become each "
                                                       "pressure sensor's zero."):
            return
        self.v0 = {"oa": statistics.fmean(w["oa_p"]), "ica": statistics.fmean(w["ica_p"])}

    def current_conditions(self, w):
        hall, T, corr = self.flows(w)
        oa = SLOPE * (statistics.fmean(w["oa_p"]) - self.v0["oa"]) * corr
        ica = SLOPE * (statistics.fmean(w["ica_p"]) - self.v0["ica"]) * corr
        return {"temp_C": T, "hall": hall, "oa_flow": oa, "ica_flow": ica}

    def update_conditions(self, w):
        c = self.current_conditions(self.window(10.0))
        self.live_var.set(f"Now: {c['temp_C']:.1f} °C · inlet {c['hall']:.0f} · OA {c['oa_flow']:.0f} · "
                          f"ICA {c['ica_flow']:.0f} mL/min")
        b = self.bench
        if not b:
            self.cond_lab.config(text="Set a benchmark to compare against", fg=MUTED)
            return
        issues = []
        if abs(c["temp_C"] - b["temp_C"]) > TOL_T:
            issues.append(f"temperature {c['temp_C'] - b['temp_C']:+.1f} °C")
        if b["hall"] > 0 and abs(c["hall"] - b["hall"]) > TOL_HALL * b["hall"]:
            issues.append(f"inlet flow {100 * (c['hall'] / b['hall'] - 1):+.0f}%")
        for k, lab in (("oa_flow", "OA flow"), ("ica_flow", "ICA flow")):
            ref = b[k]
            if abs(ref) > 5 and abs(c[k] - ref) > max(TOL_FLOW * abs(ref), 5):
                issues.append(f"{lab} {100 * (c[k] / ref - 1):+.0f}%")
        if issues:
            self.cond_lab.config(text="Conditions changed:\n" + "\n".join(issues), fg=WARN)
        else:
            self.cond_lab.config(text="Conditions match the benchmark", fg=GOOD)

    # ---------- 3. live injection detection ----------
    def take_baseline(self):
        w = self.window(BASELINE_EVERY_S)
        i0 = {k: statistics.median(w[col]) for k, col in (("oa", "oa_cell"), ("ica", "ica_cell"))}
        sig = {}
        for k, col in (("oa", "oa_cell"), ("ica", "ica_cell")):
            a = absorbance(i0[k], live_filter(w[col]))
            sig[k] = statistics.pstdev(a)
        self.base = {"t": w["t"][-1], "I0": i0, "sigma": sig,
                     "cond": self.current_conditions(self.window(10.0))}

    def threshold(self, k):
        return max(K_SIGMA * self.base["sigma"][k], A_MIN[k])

    def update_injection(self):
        w = self.window(6.0)
        if self.base is None or (self.state == "idle" and w["t"][-1] - self.base["t"] >= BASELINE_EVERY_S
                                 and self.above_since is None):
            self.take_baseline()
            if self.state == "idle" and (self.bench or self.armed_benchmark):
                self.state_var.set("Watching: baseline updated every 5 s" +
                                   (" · benchmark armed" if self.armed_benchmark else ""))
        if self.state == "idle" and not (self.bench or self.armed_benchmark):
            self.state_var.set("Not watching for injections yet: set or load a benchmark first")
            self.above_since = None
            return
        recent = self.window(1.5)
        above = False
        for k, col in (("oa", "oa_cell"), ("ica", "ica_cell")):
            a = absorbance(self.base["I0"][k], live_filter(recent[col]))
            if statistics.fmean(a[-max(1, int(HOLD_S * RATE_HZ)):]) > self.threshold(k):
                above = True
        now = w["t"][-1]
        if self.state == "idle":
            if above:
                self.above_since = self.above_since or now
                if now - self.above_since >= HOLD_S:
                    self.state = "injection"
                    self.inj = {"t0": self.above_since - PRE_S, "last_above": now}
                    self.state_var.set("Injection detected: recording...")
                    self.pos_lab.config(text="")
                    self.qual_lab.config(text="")
                    self.detail_var.set("")
            else:
                self.above_since = None
        elif self.state == "injection":
            if above:
                self.inj["last_above"] = now
            dur = now - self.inj["t0"]
            if (dur >= MIN_S and now - self.inj["last_above"] >= QUIET_S) or dur >= MAX_S:
                self.finish_injection()

    def finish_injection(self):
        d = self.since(self.inj["t0"])
        res = {}
        for k, col in (("oa", "oa_cell"), ("ica", "ica_cell")):
            a = absorbance(self.base["I0"][k], live_filter(d[col]))
            res[k + "_A"] = a
        res["oa_peak"] = max(res["oa_A"])
        res["ica_reflux"] = max(0.0, max(res["ica_A"]))
        res.update({k: v for k, v in self.base["cond"].items()})
        hit_level = OA_HIT_FRAC * self.bench["oa_peak"] if self.bench and not self.armed_benchmark else OA_HIT_A
        reached_oa = res["oa_peak"] > max(hit_level, self.threshold("oa"))
        ica_seen = res["ica_reflux"] > self.threshold("ica")
        if not reached_oa:
            position, pcol = "Advanced past the OA", BAD
        elif ica_seen:
            position, pcol = "Aimed at both branches", WARN
        else:
            position, pcol = "Aimed at the OA", GOOD
        self.n_inj += 1
        if self.armed_benchmark:
            if reached_oa:
                self.set_benchmark(res)
                quality, qcol = "Benchmark set from this injection", GOOD
            else:
                quality, qcol = "Benchmark NOT set: dye didn't reach the OA", BAD
            self.armed_benchmark = False
            self.arm_btn.config(text="Set from next injection")
        elif not self.bench:
            quality, qcol = "Quality: set a benchmark first", MUTED
        else:
            limit = max(self.bench["ica_reflux"], self.threshold("ica"))
            if not reached_oa:
                quality, qcol = "POOR: missed the OA", BAD
            elif res["ica_reflux"] <= limit:
                quality, qcol = "GOOD: reflux within the expert's", GOOD
            else:
                quality, qcol = f"POOR: reflux {res['ica_reflux'] / limit:.1f}× the expert's", BAD
        self.pos_lab.config(text=position, fg=pcol)
        self.qual_lab.config(text=quality, fg=qcol)
        rel = f" ({res['oa_peak'] / self.bench['oa_peak']:.0%} of the expert's)" if self.bench else ""
        self.detail_var.set(f"Injection {self.n_inj}: OA peak {res['oa_peak']:.3f} A{rel} · "
                            f"ICA reflux {res['ica_reflux']:.4f} A")
        self.state_var.set("Done. Watching for the next injection")
        self.save_injection(d, res, position, quality)
        self.state, self.inj, self.above_since = "idle", None, None
        self.base = None

    def save_injection(self, d, res, position, quality):
        try:
            OUT_DIR.mkdir(exist_ok=True)
            stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
            with open(OUT_DIR / f"demo_injection_{stamp}.csv", "w", newline="") as f:
                wr = csv.writer(f)
                wr.writerow(["time_s", "ads_A0_V", "ads_A1_V", "ads_A2_V", "ads_A3_V", "hall_pulses", "tank_temp_C"])
                for row in zip(d["t"], d["ica_cell"], d["oa_cell"], d["oa_p"], d["ica_p"], d["hall"], d["temp"]):
                    wr.writerow([f"{row[0] - d['t'][0]:.4f}"] + [f"{x:.5f}" for x in row[1:]])
            log = OUT_DIR / "demo_log.csv"
            new = not log.exists()
            with open(log, "a", newline="") as f:
                wr = csv.writer(f)
                if new:
                    wr.writerow(["time", "position", "quality", "oa_peak_A", "ica_reflux_A",
                                 "bench_reflux_A", "temp_C", "hall_mL_min"])
                wr.writerow([stamp, position, quality, f"{res['oa_peak']:.4f}", f"{res['ica_reflux']:.4f}",
                             f"{self.bench['ica_reflux']:.4f}" if self.bench else "",
                             f"{res['temp_C']:.2f}", f"{res['hall']:.1f}"])
        except OSError as exc:
            self.state_var.set(f"Couldn't save the injection: {exc}")

    # ---------- plot ----------
    def draw(self):
        """The cells' output voltage (dye darkens the cell, so an injection is a dip). Reference
        lines are the absorbance levels converted back to volts: V = I0 x 10^(-A)."""
        w = self.window(30.0)
        if not w or len(w["t"]) < 2:
            return
        t_end = w["t"][-1]
        x = [t - t_end for t in w["t"]]
        filt = self.filter_var.get()
        for k, col, ax in (("oa", "oa_cell", self.ax_oa), ("ica", "ica_cell", self.ax_ica)):
            v = live_filter(w[col]) if filt else w[col]
            self.lines[k].set_data(x, v)
            lo, hi = min(v), max(v)
            if self.base is not None:
                i0 = self.base["I0"][k]
                det = i0 * 10 ** (-self.threshold(k))
                self.base_lines[k].set_ydata([i0, i0])
                self.thr_lines[k].set_ydata([det, det])
                lo, hi = min(lo, det), max(hi, i0)
                if k == "ica" and self.bench:
                    lim = i0 * 10 ** (-max(self.bench["ica_reflux"], self.threshold(k)))
                    self.lim_line.set_ydata([lim, lim])
                    lo = min(lo, lim)
            pad = max((hi - lo) * 0.15, 0.002)
            ax.set_ylim(lo - pad, hi + pad)
        self.ax_oa.set_xlim(-30, 0)
        self.canvas.draw_idle()


if __name__ == "__main__":
    root = tk.Tk()
    root.geometry("1250x720")
    DemoApp(root)
    root.mainloop()
