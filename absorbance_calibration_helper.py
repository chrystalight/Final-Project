"""Guided dye dilution series for calibrating the OPT101 optical cells.

A version of calibration_gui.py that walks you through the 0-53% dye dilution
procedure (dye_dilution_series.pdf) one step at a time, so there's nothing to
work out or type except what you actually pipetted:

  1. The big banner says what to do next ("Add 0.5 mL of 33% mix").
  2. Do it, mix thoroughly, and (optionally) use Monitor to watch the reading settle.
  3. If you added a different amount than planned, type what you actually added;
     the table recalculates the dye and water in the tube from that step on.
  4. Press Record. The reading is saved with the tube's water and dye volumes,
     the step is ticked off, and the banner moves to the next step.
     REMOVE steps have no reading: take the liquid out and press "Removed it".

Step 0 (water only) sets I0, and every later step adds a point to the
absorbance calibration plot, exactly as in calibration_gui.py. Click any step
in the table to go back and record it again; double-click a trial in the
Trials table to leave it out of the fit.

Each series gets its own folder, calibration_data/dilution_series_<date-time>/,
holding the trial CSVs, the calibration summary and series_progress.json. If
you close the window part way through, the next start picks the unfinished
series back up ("Open series..." reopens any earlier one).

Uses the same firmware as calibration_gui.py (calibration_logger.ino).
Requires: pip install pyserial
"""

import json
import tkinter as tk
import tkinter.font as tkfont
from datetime import datetime
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import calibration_gui as cg
from calibration_gui import (ADS_SOURCE, BOTH, CHANNELS, MONITOR_SOURCES, CalibrationApp,
                             CalibrationPlot, LivePlot, read_session, summary_path)

SERIES_ROOT = cg.DEFAULT_DATA_DIR
SERIES_PREFIX = "dilution_series_"
PROGRESS_NAME = "series_progress.json"
TUBE_MAX_ML = 3.5

# Fraction of straight dye in each stock.
STOCKS = {"water": 0.0, "33% mix": 1 / 3, "50% mix": 0.5, "straight dye": 1.0}
STOCK_NOTE = ("Stocks: water  ·  33% mix (1 part dye : 2 parts water)  ·  "
              "50% mix (1 : 1)  ·  straight dye")

# The procedure from dye_dilution_series.pdf:
# ("phase", title) or (kind, step label, stock, planned mL) with kind "add" or "remove".
PROCEDURE = [
    ("phase", "Phase 1: start with 2.0 mL water, add 33% mix"),
    ("add", "0", "water", 2.0),
    ("add", "1", "33% mix", 0.5),
    ("add", "2", "33% mix", 0.5),
    ("add", "3", "33% mix", 0.5),
    ("remove", "", None, 1.5),
    ("phase", "Phase 2: add 50% mix"),
    ("add", "4", "50% mix", 0.5),
    ("add", "5", "50% mix", 0.5),
    ("add", "6", "50% mix", 0.5),
    ("remove", "", None, 1.5),
    ("phase", "Phase 3: add straight dye"),
    ("add", "7", "straight dye", 0.25),
    ("add", "8", "straight dye", 0.25),
    ("add", "9", "straight dye", 0.25),
    ("add", "10", "straight dye", 0.25),
]
LAST_STEP = max(int(item[1]) for item in PROCEDURE if item[0] == "add")


def new_steps():
    """The procedure's steps (phases left out), with nothing done yet."""
    steps, phase = [], ""
    for item in PROCEDURE:
        if item[0] == "phase":
            phase = item[1]
            continue
        kind, label, stock, plan = item
        steps.append({"kind": kind, "label": label, "stock": stock, "plan": plan,
                      "actual": plan, "done": False, "readings": [], "phase": phase})
    return steps


def compute(steps):
    """Fill in the tube's contents after each step from the volumes actually used."""
    dye = water = 0.0
    for s in steps:
        s["before"] = dye + water
        if s["kind"] == "add":
            f = STOCKS[s["stock"]]
            dye += s["actual"] * f
            water += s["actual"] * (1 - f)
        else:  # a well-mixed removal keeps the concentration and scales both down
            total = dye + water
            keep = max(total - s["actual"], 0.0) / total if total > 0 else 0.0
            dye, water = dye * keep, water * keep
        s["dye"], s["water"], s["total"] = dye, water, dye + water
        s["pct"] = 100 * dye / (dye + water) if dye + water > 0 else 0.0


def save_progress(folder, steps):
    folder.mkdir(parents=True, exist_ok=True)
    data = {
        "procedure": "dye dilution series 0-53%",
        "saved_at": datetime.now().isoformat(timespec="seconds"),
        "steps": [{"kind": s["kind"], "step": s["label"], "stock": s["stock"],
                   "planned_mL": s["plan"], "actual_mL": s["actual"], "done": s["done"],
                   "readings": s["readings"],
                   "tube_total_mL": round(s["total"], 6), "tube_dye_mL": round(s["dye"], 6),
                   "tube_water_mL": round(s["water"], 6), "percent_dye": round(s["pct"], 4)}
                  for s in steps],
    }
    (folder / PROGRESS_NAME).write_text(json.dumps(data, indent=1))


def load_progress(folder):
    data = json.loads((folder / PROGRESS_NAME).read_text())
    steps = new_steps()
    saved = data["steps"]
    if len(saved) != len(steps) or any(d["kind"] != s["kind"] for d, s in zip(saved, steps)):
        raise ValueError(f"{folder.name} was made with a different version of the procedure.")
    for s, d in zip(steps, saved):
        s["actual"] = float(d["actual_mL"])
        s["done"] = bool(d["done"])
        s["readings"] = [list(r) for r in d.get("readings", [])]
    return steps


def latest_unfinished_series():
    """The newest series folder that isn't finished, or None."""
    if not SERIES_ROOT.is_dir():
        return None
    for folder in sorted(SERIES_ROOT.glob(SERIES_PREFIX + "*"), reverse=True):
        if (folder / PROGRESS_NAME).exists():
            try:
                steps = load_progress(folder)
            except (OSError, ValueError, KeyError):
                continue
            return None if all(s["done"] for s in steps) else folder
    return None


def new_series_dir():
    return SERIES_ROOT / f"{SERIES_PREFIX}{datetime.now():%Y%m%d-%H%M%S}"


class DilutionHelperApp(CalibrationApp):
    def __init__(self, root):
        self.steps = new_steps()
        compute(self.steps)
        self.current = 0             # index into self.steps the banner is showing
        self.recording_step = None   # step being recorded right now
        self.series_dir = None
        self.file_step = {}          # trial CSV name -> step label, for the Trials table
        self.labeling = None         # step label for trials being added right now
        self.last_saved = None       # step label of the reading just saved
        self.step_iid, self.iid_step = {}, {}
        super().__init__(root)
        root.title("Absorbance Calibration Helper: dye dilution series")
        self.channel_var.set(BOTH)

        folder = latest_unfinished_series()
        if folder:
            try:
                self.open_series_dir(folder, "resumed")
                return
            except (OSError, ValueError, KeyError) as exc:
                messagebox.showerror("Couldn't resume the last series", str(exc))
        self.start_series()

    # ---------- UI ----------

    def _build_ui(self):
        pad = {"padx": 6, "pady": 4}
        default = tkfont.nametofont("TkDefaultFont")
        bold = default.copy()
        bold.configure(weight="bold")
        title_font = default.copy()
        title_font.configure(size=default.cget("size") + 2, weight="bold")
        action_font = default.copy()
        action_font.configure(size=default.cget("size") + 7, weight="bold")
        result_font = default.copy()
        result_font.configure(size=default.cget("size") + 3, weight="bold")

        # Treeview tag colours don't show on some Tk versions without this.
        style = ttk.Style(self.root)
        for option in ("foreground", "background"):
            style.map("Treeview", **{option: [m for m in style.map("Treeview", query_opt=option)
                                              if m[:2] != ("!disabled", "!selected")]})

        # --- top: Arduino + recording settings ---
        top = ttk.Frame(self.root)
        top.grid(row=0, column=0, columnspan=2, sticky="ew")

        conn = ttk.LabelFrame(top, text="Arduino")
        conn.pack(side="left", fill="y", **pad)
        self.port_var = tk.StringVar()
        self.port_box = ttk.Combobox(conn, textvariable=self.port_var, width=28, state="readonly")
        self.port_box.grid(row=0, column=0, **pad)
        self.refresh_btn = ttk.Button(conn, text="Refresh", command=self.refresh_ports)
        self.refresh_btn.grid(row=0, column=1, **pad)
        self.connect_btn = ttk.Button(conn, text="Connect", command=self.toggle_connection)
        self.connect_btn.grid(row=0, column=2, **pad)
        self.conn_status = tk.StringVar(value="Not connected")
        ttk.Label(conn, textvariable=self.conn_status).grid(row=1, column=0, columnspan=3, sticky="w", **pad)

        setup = ttk.LabelFrame(top, text="Recording")
        setup.pack(side="left", fill="both", expand=True, **pad)
        ttk.Label(setup, text="Channel").grid(row=0, column=0, sticky="w", **pad)
        self.channel_var = tk.StringVar(value=BOTH)
        ttk.Combobox(setup, textvariable=self.channel_var, values=list(CHANNELS) + [BOTH],
                     width=8, state="readonly").grid(row=0, column=1, sticky="w", **pad)
        self.cal_channel_var = tk.StringVar(value="A0")
        self.channel_var.trace_add("write", self.follow_channel)
        self.cal_channel_var.trace_add("write", lambda *_: self.refresh_calibration())
        ttk.Label(setup, text="Duration (s)").grid(row=0, column=2, sticky="w", **pad)
        self.duration_var = tk.StringVar(value="10")
        ttk.Spinbox(setup, textvariable=self.duration_var, from_=1, to=60, increment=1,
                    width=6).grid(row=0, column=3, sticky="w", **pad)
        self.monitor_btn = ttk.Button(setup, text="Monitor", command=self.toggle_monitor, state="disabled")
        self.monitor_btn.grid(row=0, column=4, sticky="w", padx=(18, 6), pady=4)
        self.source_var = tk.StringVar(value=ADS_SOURCE)
        self.source_box = ttk.Combobox(setup, textvariable=self.source_var, values=MONITOR_SOURCES,
                                       width=22, state="readonly")
        self.source_box.grid(row=0, column=5, sticky="w", **pad)

        ttk.Label(setup, text="I₀ (V)").grid(row=1, column=0, sticky="w", **pad)
        i0_row = ttk.Frame(setup)
        i0_row.grid(row=1, column=1, columnspan=5, sticky="w")
        self.i0_vars = {}
        for i, ch in enumerate(CHANNELS):
            ttk.Label(i0_row, text=ch).grid(row=0, column=2 * i, padx=(6 if i == 0 else 16, 4))
            self.i0_vars[ch] = tk.StringVar()
            ttk.Entry(i0_row, textvariable=self.i0_vars[ch], width=10).grid(row=0, column=2 * i + 1)
        ttk.Label(i0_row, text="set by step 0 (water only)", foreground="#666").grid(
            row=0, column=2 * len(CHANNELS), padx=12)

        # The base app records the volumes in these; the procedure fills them in.
        self.water_var = tk.StringVar()
        self.dye_var = tk.StringVar()
        self.dir_var = tk.StringVar()

        # --- left: the procedure ---
        proc = ttk.LabelFrame(self.root, text="Dye dilution series 0–53%")
        proc.grid(row=1, column=0, sticky="nsew", **pad)

        series = ttk.Frame(proc)
        series.pack(fill="x", padx=6, pady=(4, 0))
        self.series_var = tk.StringVar()
        ttk.Label(series, textvariable=self.series_var, foreground="#444").pack(side="left")
        self.load_btn = ttk.Button(series, text="Open series...", command=self.open_series)
        self.load_btn.pack(side="right", padx=(4, 0))
        self.new_btn = ttk.Button(series, text="New series", command=self.new_series)
        self.new_btn.pack(side="right", padx=4)
        ttk.Label(proc, text=STOCK_NOTE, foreground="#666").pack(anchor="w", padx=6, pady=(2, 4))

        banner = tk.Frame(proc, bg="#eaf1fb", highlightthickness=1, highlightbackground="#b9cbe6")
        banner.pack(fill="x", padx=6, pady=4)
        self.step_title_var = tk.StringVar()
        self.step_action_var = tk.StringVar()
        self.step_detail_var = tk.StringVar()
        tk.Label(banner, textvariable=self.step_title_var, font=title_font, bg="#eaf1fb",
                 fg="#1f4f8f").pack(anchor="w", padx=10, pady=(8, 0))
        tk.Label(banner, textvariable=self.step_action_var, font=action_font, bg="#eaf1fb",
                 fg="#111").pack(anchor="w", padx=10)
        tk.Label(banner, textvariable=self.step_detail_var, bg="#eaf1fb", fg="#333", justify="left",
                 wraplength=540).pack(anchor="w", padx=10, pady=(2, 8))

        controls = ttk.Frame(proc)
        controls.pack(fill="x", padx=6, pady=2)
        self.actual_label_var = tk.StringVar(value="Actually added (mL)")
        ttk.Label(controls, textvariable=self.actual_label_var).pack(side="left")
        self.actual_var = tk.StringVar()
        self.actual_entry = ttk.Entry(controls, textvariable=self.actual_var, width=7)
        self.actual_entry.pack(side="left", padx=4)
        self.actual_var.trace_add("write", self.actual_changed)
        self.plan_var = tk.StringVar()
        ttk.Label(controls, textvariable=self.plan_var, foreground="#666").pack(side="left", padx=(0, 12))
        self.record_btn = ttk.Button(controls, text="Record", command=self.start_recording, state="disabled")
        self.record_btn.pack(side="left", padx=4)
        self.done_btn = ttk.Button(controls, text="Removed it", command=self.mark_removed, state="disabled")
        self.done_btn.pack(side="left", padx=4)
        self.progress_var = tk.StringVar()
        ttk.Label(proc, textvariable=self.progress_var).pack(anchor="w", padx=6, pady=(2, 4))

        cols = ("done", "step", "action", "total", "dye", "water", "pct")
        headings = ("Done", "Step", "Action", "Total", "Dye", "Water", "% dye")
        widths = (46, 44, 240, 56, 56, 56, 56)
        tree_box = ttk.Frame(proc)
        tree_box.pack(fill="both", expand=True, padx=6, pady=2)
        self.steps_table = ttk.Treeview(tree_box, columns=cols, show="headings",
                                        height=len(PROCEDURE), selectmode="browse")
        for col, heading, width in zip(cols, headings, widths):
            self.steps_table.heading(col, text=heading)
            self.steps_table.column(col, width=width, anchor="w" if col == "action" else "center",
                                    stretch=col == "action")
        self.steps_table.tag_configure("phase", background="#dfe6f0", font=bold)
        self.steps_table.tag_configure("remove", background="#fdf3d3")
        self.steps_table.tag_configure("done", foreground="#2a7a3b")
        self.steps_table.pack(fill="both", expand=True)
        index = 0
        for item in PROCEDURE:
            if item[0] == "phase":
                self.steps_table.insert("", "end", values=("", "", item[1]), tags=("phase",))
            else:
                iid = self.steps_table.insert("", "end")
                self.step_iid[index], self.iid_step[iid] = iid, index
                index += 1
        self.steps_table.bind("<<TreeviewSelect>>", self.step_clicked)
        ttk.Label(proc, foreground="#666", justify="left", wraplength=560, text=(
            "Volumes in mL; Dye means straight dye, so % dye = dye ÷ total. Click a step to record "
            "it again. Mix well before each removal, and keep what you remove: it's at a known "
            "concentration (the % shown), useful for extra sample points.")).pack(
            anchor="w", padx=6, pady=(4, 6))

        # --- right: plots + last trial ---
        plots = ttk.Frame(self.root)
        plots.grid(row=1, column=1, sticky="nsew")
        plots.columnconfigure(0, weight=1)
        plots.rowconfigure(0, weight=1)
        plots.rowconfigure(1, weight=1)

        live = ttk.LabelFrame(plots, text="Live trace")
        live.grid(row=0, column=0, sticky="nsew", **pad)
        self.plot = LivePlot(live)
        self.plot.canvas.config(width=520, height=190)
        self.plot.pack(fill="both", expand=True, padx=4, pady=4)

        self.cal_frame = ttk.LabelFrame(plots, text="Calibration")
        self.cal_frame.grid(row=1, column=0, sticky="nsew", **pad)
        show = ttk.Frame(self.cal_frame)
        show.pack(anchor="w", padx=6, pady=(4, 0))
        ttk.Label(show, text="Show").pack(side="left")
        ttk.Combobox(show, textvariable=self.cal_channel_var, values=list(CHANNELS),
                     width=6, state="readonly").pack(side="left", padx=4)
        self.cal_plot = CalibrationPlot(self.cal_frame)
        self.cal_plot.canvas.config(width=520, height=200)
        self.cal_plot.pack(fill="both", expand=True, padx=4, pady=4)
        self.fit_var = tk.StringVar()
        ttk.Label(self.cal_frame, textvariable=self.fit_var, wraplength=560).pack(anchor="w", padx=6, pady=(0, 4))

        result = ttk.LabelFrame(plots, text="Last reading")
        result.grid(row=2, column=0, sticky="ew", **pad)
        self.mean_var = tk.StringVar(value="Mean: -")
        self.std_var = tk.StringVar(value="Std: -")
        self.abs_var = tk.StringVar()
        self.info_var = tk.StringVar()
        ttk.Label(result, textvariable=self.mean_var, font=result_font).grid(row=0, column=0, sticky="w", **pad)
        ttk.Label(result, textvariable=self.std_var, font=result_font).grid(row=0, column=1, sticky="w", padx=20)
        ttk.Label(result, textvariable=self.abs_var, font=result_font).grid(row=0, column=2, sticky="w", padx=20)
        ttk.Label(result, textvariable=self.info_var, wraplength=560).grid(
            row=1, column=0, columnspan=3, sticky="w", **pad)

        # --- bottom: every trial in this series ---
        history = ttk.LabelFrame(self.root, text="Trials in this series "
                                 "(double-click a dye trial to include or exclude it from the fit)")
        history.grid(row=2, column=0, columnspan=2, sticky="nsew", **pad)
        cols = ("stepno", "use", "time", "channel", "water", "dye", "fraction", "mean", "std", "absorbance", "n")
        headings = ("Step", "Fit", "Recorded", "Channel", "Water (mL)", "Dye (mL)", "Dye fraction",
                    "Mean (V)", "Std (mV)", "Absorbance", "N")
        self.table = ttk.Treeview(history, columns=cols, show="headings", height=4)
        for col, heading in zip(cols, headings):
            self.table.heading(col, text=heading)
            self.table.column(col, width=50 if col in ("use", "stepno") else 90, anchor="center")
        self.table.column("time", width=120)
        self.table.grid(row=0, column=0, sticky="nsew")
        scroll = ttk.Scrollbar(history, orient="vertical", command=self.table.yview)
        scroll.grid(row=0, column=1, sticky="ns")
        self.table.configure(yscrollcommand=scroll.set)
        self.table.bind("<Double-1>", self.toggle_selected)
        history.rowconfigure(0, weight=1)
        history.columnconfigure(0, weight=1)

        self.root.rowconfigure(1, weight=3)
        self.root.rowconfigure(2, weight=1)
        self.root.columnconfigure(1, weight=1)

    def table_values(self, tr):
        step = self.file_step.get(tr["file"]) or self.labeling or ""
        return (step,) + CalibrationApp.table_values(tr)

    # ---------- the procedure ----------

    def next_pending(self):
        return next((i for i, s in enumerate(self.steps) if not s["done"]), None)

    def refresh_procedure(self):
        """Recalculate the tube contents and update the steps table, banner and controls."""
        compute(self.steps)
        for i, s in enumerate(self.steps):
            done = ""
            if s["done"]:
                done = "✓" if len(s["readings"]) < 2 else f"✓ ×{len(s['readings'])}"
            if s["kind"] == "add":
                action = (f"Start: {s['plan']:g} water" if s["stock"] == "water"
                          else f"+{s['plan']:g} of {s['stock']}")
            else:
                action = f"REMOVE {s['plan']:g} (mixed) → {s['total']:.2f} left"
            if abs(s["actual"] - s["plan"]) > 1e-9:
                action += f"   (actual {s['actual']:g})"
            step = ("▶ " if i == self.current else "") + (s["label"] or "—")
            tags = [("remove" if s["kind"] == "remove" else "add")] + (["done"] if s["done"] else [])
            self.steps_table.item(self.step_iid[i], tags=tags, values=(
                done, step, action, f"{s['total']:.2f}", f"{s['dye']:.3f}", f"{s['water']:.3f}",
                f"{s['pct']:.1f}"))

        if self.current is None:
            n = sum(len(s["readings"]) for s in self.steps)
            self.step_title_var.set("Series complete")
            self.step_action_var.set(f"All {LAST_STEP + 1} steps done")
            self.step_detail_var.set(
                f"{n} readings in {self.series_dir.name}. The calibration fit is on the right. "
                "Click any step to record it again, or press New series to start over.")
            self.actual_var.set("")
            self.plan_var.set("")
            self.record_btn.config(text="Record")
            self.steps_table.selection_set(())
            return

        s = self.steps[self.current]
        if s["kind"] == "add":
            self.step_title_var.set(f"Step {s['label']} of {LAST_STEP}  ·  {s['phase']}")
            self.step_action_var.set(f"Put {s['plan']:g} mL of water in the tube" if s["stock"] == "water"
                                     else f"Add {s['plan']:g} mL of {s['stock']}")
            detail = (f"Tube after this step: {s['total']:.2f} mL = {s['dye']:.3f} mL dye + "
                      f"{s['water']:.3f} mL water  →  {s['pct']:.1f}% dye")
            if s["done"]:
                detail = (f"Recorded {len(s['readings'])}×. Press Record to take another reading "
                          f"of this step.\n") + detail
            else:
                detail = ("Mix thoroughly, then press Record"
                          + (" (this blank sets I₀)" if s["dye"] == 0 else "")
                          + ". Monitor shows the reading live if you want to watch it settle.\n" + detail)
            self.actual_label_var.set("Actually added (mL)")
            self.record_btn.config(text=f"Record step {s['label']}" + (" again" if s["done"] else ""))
            # The base app's start_recording reads the tube's volumes from these.
            self.water_var.set(f"{s['water']:.4f}")
            self.dye_var.set(f"{s['dye']:.4f}")
        else:
            self.step_title_var.set(f"Removal  ·  {s['phase']}")
            self.step_action_var.set(f"Mix well, then remove {s['plan']:g} mL")
            detail = (f"{s['total']:.2f} mL stays in the tube at {s['pct']:.1f}% dye. Keep the "
                      f"{s['actual']:g} mL you take out: it's also {s['pct']:.1f}% dye. "
                      "No reading needed. Press Removed it when you're done.")
            if s["done"]:
                detail = "Done. " + detail
            self.actual_label_var.set("Actually removed (mL)")
            self.record_btn.config(text="Record")
        if s["total"] > TUBE_MAX_ML + 1e-9:
            detail += f"\n⚠ That's more than the tube's ~{TUBE_MAX_ML:g} mL."
        self.step_detail_var.set(detail)
        self.plan_var.set(f"plan {s['plan']:g}")
        try:
            same = abs(float(self.actual_var.get()) - s["actual"]) < 1e-12
        except ValueError:
            same = False
        if not same:  # don't rewrite the entry while someone is typing a valid value in it
            self.actual_var.set(f"{s['actual']:g}")

        iid = self.step_iid[self.current]
        if self.steps_table.selection() != (iid,):
            self.steps_table.selection_set(iid)
        self.steps_table.see(iid)

    def step_clicked(self, _event=None):
        selected = self.steps_table.selection()
        if not selected:
            return
        index = self.iid_step.get(selected[0])
        if index == self.current:
            return
        if index is None or self.trial is not None:  # a phase heading, or busy recording
            if self.current is not None:
                self.steps_table.selection_set(self.step_iid[self.current])
            else:
                self.steps_table.selection_set(())
            return
        self.current = index
        self.refresh_procedure()

    def actual_changed(self, *_):
        """The volume actually added or removed for the current step was typed in."""
        if self.current is None:
            return
        s = self.steps[self.current]
        try:
            value = float(self.actual_var.get())
        except ValueError:
            return
        if value < 0 or (s["kind"] == "remove" and value > s["before"]) or s["done"]:
            return
        if abs(value - s["actual"]) < 1e-12:
            return
        s["actual"] = value
        self.refresh_procedure()
        self.save()

    def mark_removed(self):
        s = self.steps[self.current]
        s["done"] = True
        self.current = self.next_pending()
        self.save()
        self.refresh_procedure()

    def save(self):
        try:
            save_progress(self.series_dir, self.steps)
        except OSError as exc:
            messagebox.showerror("Couldn't save progress", str(exc))

    # ---------- series ----------

    def set_series(self, folder, steps, trials, latest_i0, note):
        self.series_dir = folder
        self.steps = steps
        self.dir_var.set(str(folder))
        self.file_step = {f: s["label"] for s in steps for r in s["readings"] for f in r}
        self.table.delete(*self.table.get_children())
        self.trials, self.row_trial = [], {}
        for tr in trials:
            self.add_trial(tr)
        for ch, var in self.i0_vars.items():
            var.set(f"{latest_i0[ch]:.6f}" if ch in latest_i0 else "")
        self.mean_var.set("Mean: -")
        self.std_var.set("Std: -")
        self.abs_var.set("")
        self.info_var.set("")
        self.series_var.set(f"Series: {folder.name}  ({note})")
        self.current = self.next_pending()
        self.refresh_procedure()
        self.refresh_calibration()

    def start_series(self):
        steps = new_steps()
        compute(steps)
        self.set_series(new_series_dir(), steps, [], {}, "new")
        self.plot.reset(10.0, [])
        self.progress_var.set("")

    def open_series_dir(self, folder, note):
        steps = load_progress(folder)
        summary = summary_path(folder)
        trials, latest_i0 = read_session(summary) if summary.exists() else ([], {})
        self.set_series(folder, steps, trials, latest_i0, note)
        done = sum(s["done"] for s in steps)
        self.progress_var.set(f"Opened {folder.name}: {done} of {len(steps)} steps done")

    def busy(self):
        if self.trial is not None or self.monitoring:
            messagebox.showinfo("Busy", "Wait for the recording to finish (or stop the monitor) first.")
            return True
        return False

    def new_series(self):
        if self.busy():
            return
        started = any(s["done"] for s in self.steps)
        finished = all(s["done"] for s in self.steps)
        if started and not finished and not messagebox.askokcancel(
                "Start a new series?",
                f"This series isn't finished. Everything so far is saved in {self.series_dir.name}, "
                "and Open series... can pick it back up later.\n\nStart a new series?"):
            return
        self.start_series()

    def open_series(self):
        if self.busy():
            return
        folder = filedialog.askdirectory(title="Open a dilution series folder",
                                         initialdir=SERIES_ROOT if SERIES_ROOT.is_dir() else None)
        if not folder:
            return
        folder = Path(folder)
        if not (folder / PROGRESS_NAME).exists():
            messagebox.showerror("Not a dilution series",
                                 f"{folder.name} has no {PROGRESS_NAME}, so it isn't a dilution "
                                 "series folder made by this helper.")
            return
        try:
            self.open_series_dir(folder, "reopened")
        except (OSError, ValueError, KeyError) as exc:
            messagebox.showerror("Couldn't open the series", str(exc))

    # ---------- recording (hooks into the base app) ----------

    def start_recording(self):
        if self.current is None or self.steps[self.current]["kind"] != "add":
            return
        self.refresh_procedure()  # make sure water_var/dye_var match this step
        self.recording_step = self.current
        super().start_recording()
        if self.trial is None:  # cancelled or invalid
            self.recording_step = None

    def finish_trial(self, times, volt_lists):
        s = self.steps[self.recording_step]
        before = len(self.trials)
        self.labeling = s["label"]
        try:
            super().finish_trial(times, volt_lists)
        finally:
            self.labeling = None
        files = [tr["file"] for tr in self.trials[before:]]
        for f in files:
            self.file_step[f] = s["label"]
        s["readings"].append(files)
        s["done"] = True
        self.last_saved = s["label"]
        self.current = self.next_pending()
        self.save()
        self.refresh_procedure()

    def end_trial(self):
        super().end_trial()
        self.recording_step = None
        if self.last_saved is not None:
            self.progress_var.set(f"Step {self.last_saved} saved ✓")
            self.last_saved = None

    def poll_events(self):
        super().poll_events()
        self.sync_controls()

    def sync_controls(self):
        """Enable only the controls that make sense for the current step."""
        s = self.steps[self.current] if self.current is not None else None
        idle = self.trial is None and not self.monitoring

        def want(widget, enabled):
            state = "normal" if enabled else "disabled"
            if str(widget["state"]) != state:
                widget.config(state=state)

        want(self.record_btn, idle and self.ser is not None and s is not None and s["kind"] == "add")
        want(self.done_btn, idle and s is not None and s["kind"] == "remove" and not s["done"])
        want(self.actual_entry, self.trial is None and s is not None and not s["done"])
        want(self.new_btn, idle)


if __name__ == "__main__":
    root = tk.Tk()
    DilutionHelperApp(root)
    root.mainloop()
