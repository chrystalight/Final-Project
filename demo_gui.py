"""SimOne SAYS (Sensors Assessing Your Skill): the demo GUI, a simple view of the SimOne sensors.

  1. Ready check: pump running, each branch primed (pump ripple on its pressure sensor),
     each optical cell lit and free of bubbles.
  2. Injections are marked by hand: press "Expert injection" or "Trainee injection", inject,
     and the GUI listens for 20 s. The optical baseline (I0) is the 5 s before the press.
  3. After every injection (the expert's too) an analysis tab opens: OA and ICA absorbance,
     catheter position, quality against the benchmark, and anything concerning.
  4. Benchmark: the expert's injection sets the limits (a hit needs 1/3 of the expert's OA peak;
     ICA reflux must not exceed the expert's) and records the conditions it was set under.
  5. Conditions: temperature and flows compared with the benchmark's (flags drift).

Same Arduino firmware and wiring as injection_gui.py (calibration_logger.ino, "M" command):
  ADS A0 = ICA cell, A1 = OA cell, A2 = OA pressure, A3 = ICA pressure, 99 = Hall, 98 = tank temp.
Close the injection GUI first (it holds the serial port).
No hardware? "Load expert trial..." / "Load trainee trial..." run the same analysis on a saved
recording (demo_trials/ holds a good expert injection and three trainee injections).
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
BUBBLE_FRAC = 0.08        # bubbles flagged when more than 8% of readings are spikes

# Injection analysis
BASE_S = 5.0              # baseline: the 5 s before the button press
LISTEN_S = 20.0           # listen this long after the press
K_SIGMA = 5.0             # a pulse must rise above K_SIGMA x baseline noise ...
A_MIN = {"oa": 0.004, "ica": 0.010}   # ... and above this floor
NOISY = {"oa": 0.003, "ica": 0.010}   # baseline noise (sd of absorbance) above this is a concern
# Cell health: a cell that isn't reading would show "no dye" and pass a bad injection, so each
# injection checks both cells first. Not reading = dark (air / gain resistor off), flat (the raw
# signal doesn't move at all: disconnected or stuck), or saturated (pinned at the ADC's top).
FLAT_V = 0.0003           # raw baseline sd below ~2 ADC steps = not responding
SAT_V = 4.0               # ADS1115 full scale at this gain is 4.096 V
MISSING_FRAC = 0.5        # trainee OA peak under half the expert's with no ICA dye = dye unaccounted for
OA_HIT_A = 0.036          # no benchmark yet: OA peak above this = dye reached the OA (22 labelled trials)
OA_HIT_FRAC = 1 / 3       # with a benchmark: a hit needs at least 1/3 of the expert's OA peak
                          # (22 trials: misses reached at most 0.21x the expert, hits at least 0.50x)

# Conditions (vs the benchmark)
TOL_T, TOL_HALL, TOL_FLOW = 1.0, 0.05, 0.10
# Flow exactly as injection_gui shows it: Q = slope x (V - zero), on a 1 s running mean of the
# pressure voltage, no temperature correction. The zero is this session's pump-off reading
# ("Zero pressure"), or the calibration's own zero until one is taken.
FLOW_CAL = ia.load_flow_calibration(ia.default_flow_calibration_paths())
T_CAL = ia.FLOW_CAL_TEMP_C
K_HALL = 0.764            # Hall pulses/s per mL/min

GOOD, BAD, WARN, MUTED = "#1e7b3a", "#b03a2e", "#b7791f", "#555555"
C_OA, C_ICA = "#1f8a9a", "#7a3db8"


def mu(T):
    return 2.414e-5 * 10 ** (247.8 / (T + 273.15 - 140.0))


def odd(n):
    n = max(1, int(round(n)))
    return n if n % 2 else n + 1


def absorbance(i0, volts):
    i0 = max(i0, 1e-6)
    return [math.log10(i0 / max(v, 1e-6)) for v in volts]


BRIDGE_FRAC = 0.03        # bubble bridging (the pre-23:00, 1 Dec filter): >3% brighter than the 2 s median


def live_filter(volts):
    """0.1 s median (spikes), bubble bridging (readings >3% brighter than the 2 s running median are
    cut out and bridged with a straight line), then 0.5 s mean."""
    v = ia.median_filter(list(volts), odd(ia.MEDIAN_S * RATE_HZ))
    if len(v) > 2 * RATE_HZ:
        v, _ = ia.remove_bubbles(v, RATE_HZ, frac=BRIDGE_FRAC)
    return ia.moving_average(v, max(1, round(ia.SMOOTH_S * RATE_HZ)))


def pulse_span(t, a, post, det, smooth_s=1.5, min_s=1.0):
    """The detected pulse: where a 1.5 s running mean of the absorbance stays above the detection
    level, taking the run around its highest point after the press. None if no run lasts min_s."""
    m = ia.moving_average(list(a), max(1, round(smooth_s * RATE_HZ)))
    ip = max(post, key=lambda i: m[i])
    if m[ip] <= det:
        return None
    i0 = i1 = ip
    while i0 > post[0] and m[i0 - 1] > det:
        i0 -= 1
    while i1 < post[-1] and m[i1 + 1] > det:
        i1 += 1
    return (t[i0], t[i1]) if t[i1] - t[i0] >= min_s else None


def bubble_fraction(volts):
    med = ia.median_filter(list(volts), odd(2.0 * RATE_HZ))
    return sum(1 for a, m in zip(volts, med) if a > BUBBLE_JUMP * m) / max(1, len(volts))


class DemoApp:
    def __init__(self, root):
        self.root = root
        root.title("SimOne SAYS · Sensors Assessing Your Skill")
        self.ser = None
        self.stop = None
        self.events = queue.Queue()
        self.lock = threading.Lock()
        self.buf = {k: collections.deque() for k in ["t"] + [n for n, _ in INPUTS]}
        self.v0 = {"oa": None, "ica": None}     # None = the calibration's zero (as injection_gui)
        self.bench = None
        self.listen = None         # {"kind", "t_mark", "ready", "cond"} while listening
        self.n_inj = 0
        self.ready_state = {}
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
        self.port_box = ttk.Combobox(top, textvariable=self.port_var, width=30, state="readonly")
        self.port_box.pack(side="left", padx=4)
        ttk.Button(top, text="Refresh", command=self.refresh_ports).pack(side="left")
        self.conn_btn = ttk.Button(top, text="Connect and start", command=self.toggle)
        self.conn_btn.pack(side="left", padx=6)
        ttk.Button(top, text="Zero pressure (pump off)", command=self.zero_pressure).pack(side="left", padx=6)
        self.filter_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(top, text="Filter the live plot", variable=self.filter_var).pack(side="left", padx=8)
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

        inj = ttk.LabelFrame(left, text="2 · Injections (press, then inject)", padding=8)
        inj.pack(fill="x", pady=8)
        brow = ttk.Frame(inj)
        brow.pack(fill="x")
        self.expert_btn = ttk.Button(brow, text="Expert injection", command=lambda: self.mark("expert"))
        self.expert_btn.pack(side="left", ipadx=8, ipady=4)
        self.trainee_btn = ttk.Button(brow, text="Trainee injection", command=lambda: self.mark("trainee"))
        self.trainee_btn.pack(side="left", padx=8, ipadx=8, ipady=4)
        lrow = ttk.Frame(inj)
        lrow.pack(fill="x", pady=(6, 0))
        ttk.Button(lrow, text="Load expert trial...", command=lambda: self.load_trial("expert")).pack(side="left")
        ttk.Button(lrow, text="Load trainee trial...", command=lambda: self.load_trial("trainee")).pack(side="left", padx=8)
        self.listen_var = tk.StringVar(value="")
        tk.Label(inj, textvariable=self.listen_var, font=("Segoe UI", 15, "bold"), fg=WARN,
                 anchor="w").pack(fill="x", pady=(6, 0))

        bench = ttk.LabelFrame(left, text="Benchmark (from the expert injection)", padding=8)
        bench.pack(fill="x")
        self.bench_var = tk.StringVar(value="No benchmark yet: start with an expert injection")
        tk.Label(bench, textvariable=self.bench_var, font=big, justify="left", anchor="w").pack(fill="x")
        b2 = ttk.Frame(bench)
        b2.pack(fill="x", pady=4)
        ttk.Button(b2, text="Load...", command=lambda: self.load_benchmark()).pack(side="left")
        ttk.Button(b2, text="Save as...", command=self.save_benchmark).pack(side="left", padx=4)

        cond = ttk.LabelFrame(left, text="Conditions vs benchmark", padding=8)
        cond.pack(fill="x", pady=8)
        self.cond_lab = tk.Label(cond, text="—", font=big, justify="left", anchor="w")
        self.cond_lab.pack(fill="x")
        self.live_var = tk.StringVar(value="")
        tk.Label(cond, textvariable=self.live_var, font=("Segoe UI", 11), fg=MUTED, justify="left",
                 anchor="w").pack(fill="x")

        self.tabs = ttk.Notebook(body)
        self.tabs.pack(side="left", fill="both", expand=True, padx=(10, 0))
        live = ttk.Frame(self.tabs)
        self.tabs.add(live, text="  Live  ")
        self.fig = Figure(figsize=(7.5, 6.0), dpi=100)
        self.ax_oa = self.fig.add_subplot(311)
        self.ax_ica = self.fig.add_subplot(312, sharex=self.ax_oa)
        self.ax_flow = self.fig.add_subplot(313, sharex=self.ax_oa)
        self.ax_flow.set_ylabel("flow (mL/min)")
        self.ax_flow.grid(alpha=0.3)
        self.flow_lines = {"oa": self.ax_flow.plot([], [], color=C_OA, lw=2, label="OA")[0],
                           "ica": self.ax_flow.plot([], [], color=C_ICA, lw=2, label="ICA")[0]}
        self.ax_flow.legend(loc="upper left", fontsize=8, frameon=False)
        for ax, lab in ((self.ax_oa, "OA cell output (V)"), (self.ax_ica, "ICA cell output (V)")):
            ax.set_ylabel(lab)
            ax.grid(alpha=0.3)
        self.ax_flow.set_xlabel("seconds ago")
        self.lines = {"oa": self.ax_oa.plot([], [], color=C_OA, lw=2)[0],
                      "ica": self.ax_ica.plot([], [], color=C_ICA, lw=2)[0]}
        self.base_lines = {"oa": self.ax_oa.axhline(float("nan"), color="0.5", lw=1),
                           "ica": self.ax_ica.axhline(float("nan"), color="0.5", lw=1)}
        self.mark_line = {"oa": self.ax_oa.axvline(float("nan"), color=WARN, lw=1.5),
                          "ica": self.ax_ica.axvline(float("nan"), color=WARN, lw=1.5)}
        self.fig.tight_layout()
        self.canvas = FigureCanvasTkAgg(self.fig, master=live)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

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

    def _append(self, t, vals):
        with self.lock:
            self.buf["t"].append(t)
            for n, v in vals.items():
                self.buf[n].append(v)
            while self.buf["t"] and self.buf["t"][0] < t - KEEP_S:
                for d in self.buf.values():
                    d.popleft()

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
                        vals = dict(zip(names, (float(x) for x in parts[1:])))
                    except ValueError:
                        continue
                    last = t
                    self._append(t, vals)
                base = last + 1 / RATE_HZ
            self.events.put(("stopped", None))
        except Exception as exc:
            self.events.put(("stopped", str(exc)))

    # ---------- saved trials (no hardware) ----------
    def load_trial(self, kind):
        """Evaluate a saved recording as an expert or trainee injection. Injection-GUI traces start
        with a 5 s baseline (the injection follows at ~5.5 s), so the 'press' is at 5 s; demo_data
        traces are saved with the press at 0 s."""
        if self.listen:
            return
        path = filedialog.askopenfilename(initialdir=HERE / "demo_trials", title=f"Load a {kind} trial",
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
            d = {"t": [float(r["time_s"]) for r in rows]}
            for k, c in cols.items():
                d[k] = [float(r[c]) if r[c] else float("nan") for r in rows]
            for key, col in (("oa", "pressure_zero_V"), ("ica", "ica_pressure_zero_V")):
                if rows[0].get(col):
                    self.v0[key] = float(rows[0][col])     # the recording's own pump-off zero
        except Exception as exc:
            messagebox.showerror("Load trial", f"Couldn't read {path}: {exc}")
            return
        tm = 0.0 if d["t"][0] < 0 else BASE_S
        keep = [i for i, t in enumerate(d["t"]) if tm - BASE_S <= t <= tm + LISTEN_S]
        d = {k: [v[i] for i in keep] for k, v in d.items()}
        pre = {k: [v[i] for i, t in enumerate(d["t"]) if t < tm] for k, v in d.items()}
        if len(pre["t"]) < RATE_HZ:
            messagebox.showerror("Load trial", "The recording has no baseline before the injection.")
            return
        if kind == "trainee" and not self.bench:
            if not messagebox.askokcancel("No benchmark", "There's no expert benchmark yet, so quality "
                                                          "can't be judged. Analyse anyway?"):
                return
        L = {"kind": kind, "t_mark": tm, "ready": self.ready_check(pre),
             "cond": self.current_conditions(pre), "source": Path(path).name}
        self.analyse(L, d)

    # ---------- data access ----------
    def window(self, seconds):
        """The last `seconds` of every input, as lists."""
        with self.lock:
            if not self.buf["t"]:
                return None
            t_end = self.buf["t"][-1]
            i = next((k for k, t in enumerate(self.buf["t"]) if t >= t_end - seconds), 0)
            return {n: list(d)[i:] for n, d in self.buf.items()}

    def between(self, t0, t1):
        with self.lock:
            idx = [k for k, t in enumerate(self.buf["t"]) if t0 <= t <= t1]
            if not idx:
                return None
            return {n: list(d)[idx[0]:idx[-1] + 1] for n, d in self.buf.items()}

    def latest_t(self):
        with self.lock:
            return self.buf["t"][-1] if self.buf["t"] else None

    @staticmethod
    def flows(w):
        t = w["t"]
        dt = t[-1] - t[0] if len(t) > 1 else 0
        hall = (w["hall"][-1] - w["hall"][0]) / dt / K_HALL if dt > 0 else float("nan")
        temps = [x for x in w["temp"] if x > -100]
        T = statistics.median(temps) if temps else float("nan")
        corr = mu(T_CAL) / mu(T) if temps else 1.0
        return hall, T, corr

    def flow_series(self, volts, key):
        """OA or ICA flow (mL/min) as injection_gui computes it: a 1 s running mean of the pressure
        voltage, then Q = slope x (V - zero)."""
        smooth = ia.moving_average(list(volts), max(1, round(ia.FLOW_SMOOTH_S * RATE_HZ)))
        return [FLOW_CAL.flow(v, self.v0[key]) for v in smooth]

    def current_conditions(self, w):
        hall, T, _corr = self.flows(w)
        oa = FLOW_CAL.flow(statistics.fmean(w["oa_p"]), self.v0["oa"])
        ica = FLOW_CAL.flow(statistics.fmean(w["ica_p"]), self.v0["ica"])
        return {"temp_C": T, "hall": hall, "oa_flow": oa, "ica_flow": ica}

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
            self.listen_var.set(f"Processing error: {exc}")
        self.root.after(250, self.poll)

    def tick(self):
        w = self.window(5.0)
        if not w or len(w["t"]) < RATE_HZ * 3:
            return
        self.update_ready(w)
        self.update_conditions()
        self.update_listen()
        self.draw()

    # ---------- 1. ready check ----------
    def ready_check(self, w):
        """Each check -> (ok, message)."""
        hall, _T, _ = self.flows(w)
        out = {"pump": (hall > PUMP_ON_ML_MIN,
                        f"{hall:.0f} mL/min" if hall > PUMP_ON_ML_MIN else f"no flow ({hall:.0f} mL/min)")}
        for k, col in (("oa", "oa_p"), ("ica", "ica_p")):
            rip = statistics.pstdev(w[col])
            ok = out["pump"][0] and rip > RIPPLE_PRIMED_V
            out[k + "_primed"] = (ok, ("yes" if ok else "air in the line?" if out["pump"][0] else "pump off")
                                  + f"  (ripple {rip * 1000:.0f} mV)")
        for k, col in (("oa", "oa_cell"), ("ica", "ica_cell")):
            base = statistics.median(w[col])
            frac = bubble_fraction(w[col])
            if base < CELL_DARK_V:
                out[k + "_cell"] = (False, f"dark ({base * 1000:.0f} mV): air in the cell, or gain resistor off")
            elif frac > BUBBLE_FRAC:
                out[k + "_cell"] = (False, f"bubbles ({frac:.0%} of readings): clear the cell")
            else:
                out[k + "_cell"] = (True, f"clear ({base:.2f} V)")
        return out

    def update_ready(self, w):
        self.ready_state = self.ready_check(w)
        for key, (ok, msg) in self.ready_state.items():
            self.checks[key].config(text=("✓ " if ok else "✗ ") + msg, fg=GOOD if ok else BAD)
        ready = all(ok for ok, _ in self.ready_state.values())
        self.ready_overall.config(text="READY TO INJECT" if ready else "NOT READY", fg=GOOD if ready else BAD)

    # ---------- benchmark ----------
    def show_benchmark(self):
        b = self.bench
        if not b:
            self.bench_var.set("No benchmark yet: start with an expert injection")
            return
        self.bench_var.set(f"Max ICA reflux: {b['ica_reflux']:.4f} A\n"
                           f"Expert OA peak: {b['oa_peak']:.3f} A (a hit needs {OA_HIT_FRAC * b['oa_peak']:.3f})\n"
                           f"Set {b['set_at'].replace('T', ' ')} at "
                           f"{b['temp_C']:.1f} °C, {b['hall']:.0f} mL/min")

    def save_benchmark(self, path=None, quiet=False):
        if not self.bench:
            if not quiet:
                messagebox.showinfo("Benchmark", "No benchmark to save yet.")
            return
        path = path or filedialog.asksaveasfilename(defaultextension=".json", initialfile="demo_benchmark.json",
                                                    filetypes=[("Benchmark", "*.json")])
        if path:
            Path(path).write_text(json.dumps(self.bench, indent=2))

    def load_benchmark(self, path=None):
        path = path or filedialog.askopenfilename(filetypes=[("Benchmark", "*.json")])
        if not path:
            return
        try:
            self.bench = json.loads(Path(path).read_text())
            self.show_benchmark()
        except Exception as exc:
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

    def condition_issues(self, c):
        b = self.bench
        issues = []
        if not b:
            return issues
        if abs(c["temp_C"] - b["temp_C"]) > TOL_T:
            issues.append(f"temperature {c['temp_C'] - b['temp_C']:+.1f} °C vs the expert's")
        if b["hall"] > 0 and abs(c["hall"] - b["hall"]) > TOL_HALL * b["hall"]:
            issues.append(f"inlet flow {c['hall']:.0f} mL/min vs the expert's {b['hall']:.0f}")
        for k, lab in (("oa_flow", "OA flow"), ("ica_flow", "ICA flow")):
            ref = b[k]
            if abs(c[k] - ref) > max(TOL_FLOW * abs(ref), 5):
                issues.append(f"{lab} {c[k]:.0f} mL/min vs the expert's {ref:.0f}")
        return issues

    def update_conditions(self):
        c = self.current_conditions(self.window(10.0))        # steadier, for the conditions check
        now = self.current_conditions(self.window(1.4))       # the injection GUI monitor's averaging
        self.live_var.set(f"Now: {c['temp_C']:.1f} °C · inlet {c['hall']:.0f} · OA {now['oa_flow']:.0f} · "
                          f"ICA {now['ica_flow']:.0f} mL/min")
        if not self.bench:
            self.cond_lab.config(text="Set a benchmark to compare against", fg=MUTED)
            return
        issues = self.condition_issues(c)
        if issues:
            self.cond_lab.config(text="Conditions changed:\n" + "\n".join(issues), fg=WARN)
        else:
            self.cond_lab.config(text="Conditions match the benchmark", fg=GOOD)

    # ---------- 2. marked injections ----------
    def mark(self, kind):
        if self.listen:
            return
        w = self.window(BASE_S)
        if not w or w["t"][-1] - w["t"][0] < BASE_S - 0.5:
            messagebox.showinfo("Injection", "Need at least 5 s of data first (for the baseline).")
            return
        if kind == "trainee" and not self.bench:
            if not messagebox.askokcancel("No benchmark", "There's no expert benchmark yet, so quality "
                                                          "can't be judged. Analyse anyway?"):
                return
        self.listen = {"kind": kind, "t_mark": w["t"][-1], "ready": dict(self.ready_state),
                       "cond": self.current_conditions(self.window(10.0))}
        self.expert_btn.config(state="disabled")
        self.trainee_btn.config(state="disabled")

    def update_listen(self):
        if not self.listen:
            return
        left = self.listen["t_mark"] + LISTEN_S - self.latest_t()
        who = "Expert" if self.listen["kind"] == "expert" else "Trainee"
        if left > 0 and self.ser is not None:
            self.listen_var.set(f"{who}: inject now · listening, {left:.0f} s left")
            return
        # 20 s are up (or the stream stopped early: analyse what there is)
        listen, self.listen = self.listen, None
        self.listen_var.set("")
        self.expert_btn.config(state="normal")
        self.trainee_btn.config(state="normal")
        self.analyse(listen)

    def analyse(self, L, d=None):
        """L: kind, t_mark, ready (checks at the press), cond (conditions at the press).
        d: the data (default: the live buffer from 5 s before the press to 20 s after)."""
        tm = L["t_mark"]
        d = d or self.between(tm - BASE_S, tm + LISTEN_S)
        t = [x - tm for x in d["t"]]
        pre = [i for i, x in enumerate(t) if x < 0]
        post = [i for i, x in enumerate(t) if x >= 0]
        if len(pre) < RATE_HZ or len(post) < RATE_HZ:
            messagebox.showinfo("Injection", "Not enough data around the button press to analyse.")
            return
        res = {"kind": L["kind"], "t": t, "source": L.get("source")}
        for k, col in (("oa", "oa_cell"), ("ica", "ica_cell")):
            raw = d[col]
            i0 = statistics.median([raw[i] for i in pre])
            a = absorbance(i0, live_filter(raw))
            sigma = statistics.pstdev([a[i] for i in pre])
            res[k] = {"A": a, "I0": i0, "sigma": sigma, "det": max(K_SIGMA * sigma, A_MIN[k]),
                      "peak": max(a[i] for i in post), "t_peak": t[max(post, key=lambda i: a[i])],
                      "bubbles": bubble_fraction([raw[i] for i in post]),
                      "late": a[post[-1]] > 0.8 * max(a[i] for i in post) and max(a[i] for i in post) > max(K_SIGMA * sigma, A_MIN[k])}
            res[k]["span"] = pulse_span(t, a, post, res[k]["det"])
            raw_sd = statistics.pstdev([raw[i] for i in pre])
            res[k]["fault"] = ("dark" if i0 < CELL_DARK_V else "flat" if raw_sd < FLAT_V
                               else "saturated" if i0 > SAT_V else None)
        oa, ica = res["oa"], res["ica"]
        oa_ok, ica_ok = oa["fault"] is None, ica["fault"] is None
        why = {"dark": "dark: air in the cell or gain resistor off", "flat": "flat: not responding",
               "saturated": "saturated: pinned at the top of the ADC range"}
        b = self.bench if L["kind"] == "trainee" else None
        hit_level = max(OA_HIT_FRAC * b["oa_peak"] if b else (oa["det"] if L["kind"] == "expert" else OA_HIT_A),
                        oa["det"])
        reached = oa["peak"] > hit_level
        ica_seen = ica["peak"] > ica["det"]
        limit = max(b["ica_reflux"], ica["det"]) if b else None
        res.update(hit_level=hit_level, limit=limit, reached=reached)

        if not oa_ok:
            position, pcol = "Position unknown: OA cell not reading", WARN
        elif not reached:
            position, pcol = "Advanced past the OA", BAD
        elif not ica_ok:
            position, pcol = "Reached the OA (ICA cell not reading)", WARN
        elif ica_seen:
            position, pcol = "Aimed at both branches", WARN
        else:
            position, pcol = "Aimed at the OA", GOOD

        concerns = []
        if oa["peak"] < oa["det"] and ica["peak"] < ica["det"]:
            concerns.append("No dye seen in either cell: was the injection made within the 20 s?")
        for k, name in (("oa", "OA"), ("ica", "ICA")):
            r = res[k]
            if r["fault"]:
                concerns.append(f"{name} cell NOT READING ({why[r['fault']]}; baseline {r['I0'] * 1000:.0f} mV): "
                                f"its result can't be trusted")
            if r["bubbles"] > BUBBLE_FRAC:
                concerns.append(f"Bubbles in the {name} cell during the injection ({r['bubbles']:.0%} of readings)")
            if r["sigma"] > NOISY[k]:
                concerns.append(f"{name} baseline was noisy before the injection (sd {r['sigma']:.4f} A)")
            if r["late"]:
                concerns.append(f"{name} signal still near its peak at 20 s: dye may still have been arriving")
        for key, (ok, msg) in L["ready"].items():
            if not ok:
                concerns.append(f"At injection time: {key.replace('_', ' ')}: {msg}")
        if L["kind"] == "trainee":
            concerns += [f"Conditions changed: {x}" for x in self.condition_issues(L["cond"])]
        if b and oa_ok and ica_ok and oa["peak"] < MISSING_FRAC * b["oa_peak"] and not ica_seen:
            concerns.append(f"The OA got only {oa['peak'] / b['oa_peak']:.0%} of the expert's dye, yet the ICA "
                            f"saw none: the dye went somewhere, so check the ICA cell")

        self.n_inj += 1
        if L["kind"] == "expert":
            if not (oa_ok and ica_ok):
                bad_cells = " and ".join(n for n, ok in (("OA", oa_ok), ("ICA", ica_ok)) if not ok)
                quality, qcol = f"Benchmark NOT set: {bad_cells} cell not reading. Fix it and repeat", BAD
            elif reached:
                self.bench = {"oa_peak": oa["peak"], "ica_reflux": max(0.0, ica["peak"]),
                              "set_at": datetime.now().isoformat(timespec="seconds"), **L["cond"]}
                self.save_benchmark(BENCH_DEFAULT, quiet=True)
                self.show_benchmark()
                quality, qcol = "Benchmark set from this injection", GOOD
                if ica_seen:
                    concerns.append(f"The expert's injection had measurable ICA reflux ({ica['peak']:.4f} A): "
                                    f"that is now the allowed limit")
            else:
                quality, qcol = "Benchmark NOT set: no clear OA pulse. Repeat the expert injection", BAD
        elif not b:
            quality, qcol = "Quality: no benchmark yet", MUTED
        elif not oa_ok:
            quality, qcol = "UNVERIFIED: OA cell not reading", WARN
        elif reached and not ica_ok:
            quality, qcol = "UNVERIFIED: ICA cell not reading, so reflux can't be judged", WARN
        elif not reached:
            quality, qcol = "POOR: missed the OA", BAD
        elif ica["peak"] <= limit:
            quality, qcol = "GOOD: reflux within the expert's", GOOD
        else:
            quality, qcol = f"POOR: reflux {ica['peak'] / limit:.1f}× the expert's", BAD
        res.update(position=position, quality=quality)
        self.add_tab(res, position, pcol, quality, qcol, concerns, b)
        self.save_injection(d, res, concerns)

    def add_tab(self, res, position, pcol, quality, qcol, concerns, b):
        who = "expert" if res["kind"] == "expert" else "trainee"
        frame = ttk.Frame(self.tabs, padding=6)
        self.tabs.add(frame, text=f"  {self.n_inj} · {who}  ")
        if res.get("source"):
            tk.Label(frame, text=f"From {res['source']}", font=("Segoe UI", 10), fg=MUTED, anchor="w").pack(fill="x")
        head = ttk.Frame(frame)
        head.pack(fill="x")
        tk.Label(head, text=position, font=("Segoe UI", 18, "bold"), fg=pcol, anchor="w").pack(fill="x")
        tk.Label(head, text=quality, font=("Segoe UI", 18, "bold"), fg=qcol, anchor="w").pack(fill="x")
        rel = f" ({res['oa']['peak'] / b['oa_peak']:.0%} of the expert's)" if b else ""
        lim = f" · limit {res['limit']:.4f}" if res["limit"] is not None else ""
        tk.Label(head, text=f"OA peak {res['oa']['peak']:.3f} A{rel} · ICA reflux {res['ica']['peak']:.4f} A{lim}",
                 font=("Segoe UI", 12), anchor="w").pack(fill="x")
        ctext = "\n".join("• " + c for c in concerns) if concerns else "No concerns"
        tk.Label(head, text=ctext, font=("Segoe UI", 12), fg=WARN if concerns else GOOD, anchor="w",
                 justify="left", wraplength=760).pack(fill="x", pady=(4, 2))

        fig = Figure(figsize=(7.5, 4.0), dpi=100)
        ax1 = fig.add_subplot(211)
        ax2 = fig.add_subplot(212, sharex=ax1)
        t = res["t"]
        for ax, k, c, lab in ((ax1, "oa", C_OA, "OA absorbance"), (ax2, "ica", C_ICA, "ICA absorbance")):
            r = res[k]
            ax.axvspan(-BASE_S, 0, color="#dfe8f5", zorder=0)
            ax.axhline(0, color="0.6", lw=0.8)
            if r["span"]:
                ax.axvspan(*r["span"], color=c, alpha=0.18, zorder=0)   # the detected pulse
            ax.plot(t, [max(0.0, x) for x in r["A"]], color=c, lw=2)    # negative absorbance clipped
            ax.set_ylim(bottom=0)
            ax.axhline(r["det"], color="0.4", ls="--", lw=1)
            ax.set_ylabel(lab)
            ax.grid(alpha=0.3)
        ax1.axhline(res["hit_level"], color=GOOD, ls=":", lw=2)
        if res["limit"] is not None:
            ax2.axhline(res["limit"], color=BAD, ls=":", lw=2)
        # scale each panel to show its trace and its reference lines (noise alone looks small)
        for ax, k, extra in ((ax1, "oa", res["hit_level"]), (ax2, "ica", res["limit"] or 0)):
            ax.set_ylim(0, 1.25 * max(max(res[k]["A"]), res[k]["det"], extra))
        ax2.set_xlabel("seconds after the button press")
        ax2.set_xlim(-BASE_S, LISTEN_S)
        fig.tight_layout()
        FigureCanvasTkAgg(fig, master=frame).get_tk_widget().pack(fill="both", expand=True)
        self.tabs.select(frame)

    def save_injection(self, d, res, concerns):
        try:
            OUT_DIR.mkdir(exist_ok=True)
            stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
            with open(OUT_DIR / f"demo_{res['kind']}_{stamp}.csv", "w", newline="") as f:
                wr = csv.writer(f)
                wr.writerow(["time_s", "ads_A0_V", "ads_A1_V", "ads_A2_V", "ads_A3_V", "hall_pulses", "tank_temp_C"])
                for row in zip(res["t"], d["ica_cell"], d["oa_cell"], d["oa_p"], d["ica_p"], d["hall"], d["temp"]):
                    wr.writerow([f"{row[0]:.4f}"] + [f"{x:.5f}" for x in row[1:]])
            log = OUT_DIR / "demo_log.csv"
            new = not log.exists()
            with open(log, "a", newline="") as f:
                wr = csv.writer(f)
                if new:
                    wr.writerow(["time", "kind", "position", "quality", "oa_peak_A", "ica_reflux_A",
                                 "bench_oa_peak_A", "bench_reflux_A", "concerns"])
                wr.writerow([stamp, res["kind"], res["position"], res["quality"], f"{res['oa']['peak']:.4f}",
                             f"{res['ica']['peak']:.4f}",
                             f"{self.bench['oa_peak']:.4f}" if self.bench else "",
                             f"{self.bench['ica_reflux']:.4f}" if self.bench else "", " | ".join(concerns)])
        except OSError as exc:
            self.listen_var.set(f"Couldn't save the injection: {exc}")

    # ---------- live plot ----------
    def draw(self):
        """The cells' output voltage over the last 30 s (dye darkens the cell, so an injection is a dip)."""
        w = self.window(30.0)
        if not w or len(w["t"]) < 2:
            return
        t_end = w["t"][-1]
        x = [t - t_end for t in w["t"]]
        filt = self.filter_var.get()
        for k, col, ax in (("oa", "oa_cell", self.ax_oa), ("ica", "ica_cell", self.ax_ica)):
            v = live_filter(w[col]) if filt else w[col]
            self.lines[k].set_data(x, v)
            n0 = max(1, int(BASE_S * RATE_HZ))
            i0 = statistics.median(w[col][-n0:]) if not self.listen else None
            if i0 is not None:
                self.base_lines[k].set_ydata([i0, i0])
            xm = self.listen["t_mark"] - t_end if self.listen else float("nan")
            self.mark_line[k].set_xdata([xm, xm])
            lo, hi = min(v), max(v)
            pad = max((hi - lo) * 0.15, 0.002)
            ax.set_ylim(lo - pad, hi + pad)
        flows = {k: self.flow_series(w[col], k) for k, col in (("oa", "oa_p"), ("ica", "ica_p"))}
        for k, q in flows.items():
            self.flow_lines[k].set_data(x, q)
        lo = min(min(q) for q in flows.values())
        hi = max(max(q) for q in flows.values())
        pad = max((hi - lo) * 0.15, 2.0)
        self.ax_flow.set_ylim(lo - pad, hi + pad)
        self.ax_oa.set_xlim(-30, 0)
        self.canvas.draw_idle()


if __name__ == "__main__":
    root = tk.Tk()
    root.geometry("1300x780")
    DemoApp(root)
    root.mainloop()
