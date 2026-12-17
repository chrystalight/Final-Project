"""Dye delivered past one OPT101 cell during an injection.

Turns a recorded voltage trace into dye concentration with the cell's
calibration (the calibration GUI's summary CSVs), finds the dye pulse and
integrates it:

    dye volume past the cell = integral of Q(t) c(t) dt

c is the dye fraction (mL of dye per mL of fluid, the units the calibration
uses, relative to straight dye), so the result is in mL of straight dye. Q is
the volumetric flow through the cell: measured over time by the OA pressure
sensor (through the flow calibration from flow_calibration/), or a fixed
value entered by hand. With the catheter in the OA all the dye should pass the
OA cell, so the result is compared with the dye injected (recovery R), and the
steady flow that would make the two agree is also reported (indicator
dilution: Q = V_injected / integral of c dt).

The calibration is used as measured rather than as a straight line, because
absorbance against dye fraction is clearly curved for these cells: dye
fraction is read off a monotonic piecewise-linear curve through the
calibration points (replicates averaged, anchored at zero dye = zero
absorbance).

Command line, for a saved trace:
    python injection_analysis.py injection_data/A0_inject_....csv --injected 0.5
(flow from the trace's pressure_V column, or give --flow in mL/min)
"""

import argparse
import csv
import math
import statistics
from pathlib import Path

from calibration_gui import SUMMARY_STEM, read_session

HERE = Path(__file__).resolve().parent
# The dye dilution series (0-53 % straight dye) for both cells, recorded 30 Nov 2026.
DEFAULT_CAL_DIR = HERE / "calibration_data" / "dilution_series_20261130-133439"
# The OA pressure sensor against timed volume collection, 30 Nov 2026.
FLOW_CAL_DIR = HERE / "flow_calibration" / "flow_data"
FLOW_SUMMARY_STEM = "flow_calibration_summary"
ICA_FLOW_SUMMARY_STEM = "ica_flow_calibration_summary"  # 16 Dec timed collection on the ICA branch
FLOW_CAL_TEMP_C = 22.631  # water temperature during the 30 Nov flow calibration (external thermometer)
ICA_FLOW_CAL_TEMP_C = 24.1  # tank temperature during the 16 Dec ICA flow calibration

# Filter settings, shared with the live display in injection_gui.py.
MEDIAN_S = 0.1   # running median: removes spikes (bubbles) shorter than about half of this
BUBBLE_S = 2.0   # running median that removes bubbles (spikes up to ~1 s long)
BUBBLE_FRAC = 0.10  # bubble count for the diagnosis: samples >10% off that median (brighter or darker)
# Which bubble filter analyze() uses (switchable in the injection GUI, for sanity checks):
#   "median": a plain 2 s running median (since 23:18 on 1 Dec, the current default)
#   "bridge": cut out samples >3% brighter than the 2 s median and bridge them with a line
#             (the filter in use before the 23:00 changes on 1 Dec)
#   "off":    no bubble step (0.1 s median and 0.5 s mean only)
BUBBLE_MODES = {"2 s median (current)": "median", "bubble bridging (before 23:00, 1 Dec)": "bridge",
                "no bubble filter": "off"}
BUBBLE_MODE = "median"
SMOOTH_S = 0.5   # then a running mean: smooths noise without shifting the pulse in time
DETECT_S = 1.5   # detection looks at a 1.5 s running mean of the absorbance (pulses last seconds)
LOW_GAIN_V = 0.1   # an OPT101 baseline under this means its 1 MOhm feedback isn't connected (low gain)
DEAD_V = 0.005     # under this (about 25 ADC steps) the cell is too dark to use at all
FLOW_SMOOTH_S = 1.0  # running mean on the pressure signal: averages out pump pulsation


# ---------- calibration ----------

def isotonic_blocks(xs, ys, ws):
    """Pool adjacent violators: merge neighbouring points until absorbance strictly
    increases with dye fraction. Merged points take the weighted mean x and y."""
    blocks = []  # [x_sum_w, y_sum_w, w]
    for x, y, w in zip(xs, ys, ws):
        blocks.append([x * w, y * w, w])
        while len(blocks) > 1 and blocks[-2][1] / blocks[-2][2] >= blocks[-1][1] / blocks[-1][2]:
            xw, yw, ww = blocks.pop()
            blocks[-1][0] += xw
            blocks[-1][1] += yw
            blocks[-1][2] += ww
    return [b[0] / b[2] for b in blocks], [b[1] / b[2] for b in blocks]


def scatter_sigma(xs, ys):
    """Calibration scatter in absorbance, without assuming a curve shape: predict each
    interior point from its two neighbours by linear interpolation. Each residual
    contains the point's own error plus about half of each neighbour's, so its
    variance is about 1.5 sigma^2."""
    residuals = []
    for i in range(1, len(xs) - 1):
        w = (xs[i] - xs[i - 1]) / (xs[i + 1] - xs[i - 1])
        residuals.append(ys[i] - (ys[i - 1] + w * (ys[i + 1] - ys[i - 1])))
    if not residuals:
        return None
    return math.sqrt(statistics.fmean(r * r for r in residuals) / 1.5)


class Calibration:
    """Absorbance against dye fraction for one cell, as a monotonic piecewise-linear curve."""

    def __init__(self, fractions, absorbances, sources=()):
        groups = {}
        for x, a in zip(fractions, absorbances):
            groups.setdefault(round(x, 6), []).append(a)
        levels = sorted(groups)
        if len(levels) < 2:
            raise ValueError("The calibration needs dye trials at 2 or more different fractions.")
        means = [statistics.fmean(groups[x]) for x in levels]
        self.points = list(zip(levels, means))       # averaged measurements, for plotting
        self.n_trials = len(fractions)
        self.sources = list(sources)
        self.sigma_A = scatter_sigma(levels, means)  # None with fewer than 3 levels

        xs, ys = isotonic_blocks(levels, means, [len(groups[x]) for x in levels])
        if ys[0] <= 0:
            raise ValueError("The lowest calibration level has no positive absorbance; "
                             "check its I0.")
        self.xs = [0.0] + xs  # zero dye, zero absorbance (absorbance is relative to I0)
        self.As = [0.0] + ys
        self.max_A, self.max_fraction = self.As[-1], self.xs[-1]

    def _segment(self, a):
        """Index i of the segment As[i]..As[i+1] containing absorbance a (clamped to the ends)."""
        for i in range(len(self.As) - 1):
            if a <= self.As[i + 1]:
                return i
        return len(self.As) - 2

    def slope_at(self, a):
        """dA/d(fraction) at absorbance a."""
        i = 0 if a <= 0 else self._segment(a)
        return (self.As[i + 1] - self.As[i]) / (self.xs[i + 1] - self.xs[i])

    def fraction(self, a):
        """Dye fraction for absorbance a, and whether a is above the calibrated range.
        Below zero the first segment is extended, so baseline noise averages out
        instead of being clipped to zero; above the range it is clamped to the top
        level, which underestimates."""
        if a <= 0:
            return a / self.slope_at(0.0), False
        if a > self.max_A:
            return self.max_fraction, True
        i = self._segment(a)
        return self.xs[i] + (a - self.As[i]) / self.slope_at(a), False

    def excess(self, a, a_background=0.0):
        """Dye fraction added on top of the background, for absorbance a measured against a
        dyed baseline whose own absorbance against clear water is a_background.
        The curve is not linear, so fraction(a) alone is only right on a clear baseline:
        convert a_background + a against clear water, then take off the background's fraction."""
        if a_background <= 0:
            return self.fraction(a)[0]
        return self.fraction(a_background + a)[0] - self.fraction(a_background)[0]

    def describe(self):
        text = (f"{self.n_trials} dye trials at {len(self.points)} levels, up to fraction "
                f"{self.max_fraction:.3f} (A = {self.max_A:.3f})")
        if self.sigma_A is not None:
            text += f", scatter σA = {self.sigma_A:.4f}"
        return text


def background_absorbance(i0_clear_V, i0_V):
    """Absorbance of a trial's baseline against the clear-water reference baseline of the same
    run (the first trial after fresh water, with the cells untouched since). Dye only darkens a
    cell, so a baseline brighter than the reference counts as clear (0)."""
    if not i0_clear_V or not i0_V or i0_V <= 0:
        return 0.0
    return max(0.0, math.log10(i0_clear_V / i0_V))


def find_summaries(root=HERE):
    """Every calibration summary CSV under the project folder."""
    return sorted(p for p in root.rglob(f"{SUMMARY_STEM}*.csv") if ".git" not in p.parts)


def default_calibration_paths():
    """The summaries in DEFAULT_CAL_DIR, or every summary in the project if it's missing."""
    return sorted(DEFAULT_CAL_DIR.glob(f"{SUMMARY_STEM}*.csv")) or find_summaries()


def load_calibration(paths, channel):
    """Build the calibration for one channel from the included dye trials in the summaries."""
    fractions, absorbances, sources = [], [], []
    for path in paths:
        trials, _ = read_session(Path(path))
        used = [t for t in trials if t["channel"] == channel and t["A"] is not None and t["included"]]
        if used:
            sources.append(Path(path))
        fractions += [t["fraction"] for t in used]
        absorbances += [t["A"] for t in used]
    if not fractions:
        raise ValueError(f"No {channel} dye trials with an absorbance in the calibration files.")
    return Calibration(fractions, absorbances, sources)


class FlowCalibration:
    """OA flow from the OA pressure sensor voltage: a straight line through the timed
    volume collections, Q = slope x (V - V0) in mL/min. V0 is the voltage at zero
    flow; a pump-off reading taken on the day (zero_V) can replace it, which removes
    any offset from tubing heights or sensor drift since the calibration."""

    def __init__(self, volts, flows, sources=()):
        n = len(volts)
        if n < 3:
            raise ValueError("The flow calibration needs 3 or more trials with a collected volume.")
        mv, mq = statistics.fmean(volts), statistics.fmean(flows)
        sxx = sum((v - mv) ** 2 for v in volts)
        if sxx <= 0:
            raise ValueError("The flow calibration trials all have the same voltage.")
        self.slope = sum((v - mv) * (q - mq) for v, q in zip(volts, flows)) / sxx  # mL/min per V
        if self.slope <= 0:
            raise ValueError("Flow doesn't increase with pressure voltage in the calibration.")
        intercept = mq - self.slope * mv
        self.v0 = -intercept / self.slope
        resid = [q - (intercept + self.slope * v) for v, q in zip(volts, flows)]
        self.s = math.sqrt(sum(r * r for r in resid) / (n - 2))  # scatter about the line, mL/min
        ss_tot = sum((q - mq) ** 2 for q in flows)
        self.r2 = 1 - sum(r * r for r in resid) / ss_tot if ss_tot else float("nan")
        self.n, self.mean_v, self.sxx = n, mv, sxx
        self.v_range = (min(volts), max(volts))
        self.q_range = (min(flows), max(flows))
        self.sources = list(sources)

    def flow(self, v, zero_V=None):
        """Flow in mL/min at pressure voltage v."""
        return self.slope * (v - (self.v0 if zero_V is None else zero_V))

    def sd_flow(self, v):
        """1 sigma uncertainty of a flow worked out from a mean voltage v, in mL/min.
        This is the prediction interval of the fit: the scatter between calibration
        trials (collection timing, zero shifts) plus the uncertainty of the line."""
        return self.s * math.sqrt(1 + 1 / self.n + (v - self.mean_v) ** 2 / self.sxx)

    def describe(self):
        return (f"Q = {self.slope:.0f} x (V - {self.v0:.4f}) mL/min, {self.n} trials "
                f"{self.q_range[0]:.0f}-{self.q_range[1]:.0f} mL/min, R² = {self.r2:.3f}, "
                f"scatter {self.s:.1f} mL/min")


def default_flow_calibration_paths():
    """Every flow calibration summary in FLOW_CAL_DIR."""
    return sorted(FLOW_CAL_DIR.glob(f"{FLOW_SUMMARY_STEM}*.csv"))


def default_ica_flow_calibration_paths():
    """Every ICA flow calibration summary in FLOW_CAL_DIR (same format; the pressure column is
    still named oa_mean_V because the logger records one sensor at a time)."""
    return sorted(FLOW_CAL_DIR.glob(f"{ICA_FLOW_SUMMARY_STEM}*.csv"))


def load_flow_calibration(paths):
    """Fit the OA pressure sensor from the trials with a collected volume in the summaries."""
    volts, flows, sources = [], [], []
    for path in paths:
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f))
        if rows and not {"oa_mean_V", "flow_mL_min"} <= set(rows[0]):
            raise ValueError(f"{Path(path).name} isn't a flow calibration summary with OA pressure "
                             "(it needs oa_mean_V and flow_mL_min columns).")
        used = 0
        for r in rows:
            try:
                v, q = float(r["oa_mean_V"]), float(r["flow_mL_min"])
            except (TypeError, ValueError):
                continue  # no volume entered for this trial
            if math.isfinite(v) and math.isfinite(q):
                volts.append(v)
                flows.append(q)
                used += 1
        if used:
            sources.append(Path(path))
    if not volts:
        raise ValueError("No flow calibration trials with both an OA voltage and a collected volume.")
    return FlowCalibration(volts, flows, sources)


# ---------- filtering ----------

def median_filter(values, k):
    """Centred running median over k samples: removes short spikes such as bubbles."""
    h = k // 2
    out = []
    for i in range(len(values)):
        window = sorted(values[max(0, i - h):i + h + 1])
        out.append(window[len(window) // 2])
    return out


def robust_sigma(values):
    """Standard deviation estimated from the median absolute deviation: ignores outliers."""
    m = statistics.median(values)
    return 1.4826 * statistics.median(abs(v - m) for v in values)


def remove_bubbles(volts, rate, window_s=BUBBLE_S, frac=BUBBLE_FRAC, k=5.0, pad_s=0.2, both=False):
    """A bubble in the cell makes it briefly brighter or darker than the running median.
    Samples brighter (with both=True, brighter or darker) than the running median by more
    than frac of it and k robust sigma,
    plus pad_s either side, are replaced by a straight line across the gap. The running
    median follows a dye pulse (it is slow and monotonic on each side), so dye is kept.
    Returns the cleaned voltages and the fraction of samples replaced."""
    n = len(volts)
    trend = median_filter(volts, 2 * round(window_s * rate / 2) + 1)
    resid = [v - tr for v, tr in zip(volts, trend)]
    s = max(robust_sigma(resid), 1e-6)
    level = statistics.median(volts)  # so a dark stretch (dye at its peak) doesn't shrink the floor to 0
    bad = [(abs(r) if both else r) > max(k * s, frac * max(tr, level)) for r, tr in zip(resid, trend)]
    pad = round(pad_s * rate)
    mask = [False] * n
    for i, b in enumerate(bad):
        if b:
            for j in range(max(0, i - pad), min(n, i + pad + 1)):
                mask[j] = True
    out = list(volts)
    i = 0
    while i < n:
        if not mask[i]:
            i += 1
            continue
        j = i
        while j < n and mask[j]:
            j += 1
        a = out[i - 1] if i > 0 else trend[i]
        b = volts[j] if j < n else a
        for m in range(i, j):
            out[m] = a + (b - a) * (m - i + 1) / (j - i + 1)
        i = j
    return out, sum(mask) / n


def moving_average(values, k):
    """Centred running mean over k samples. Zero phase, so the pulse doesn't shift in time."""
    if k <= 1:
        return list(values)
    h = k // 2
    prefix = [0.0]
    for v in values:
        prefix.append(prefix[-1] + v)
    n = len(values)
    return [(prefix[min(n, i + h + 1)] - prefix[max(0, i - h)]) / (min(n, i + h + 1) - max(0, i - h))
            for i in range(n)]


# ---------- analysis ----------

def analyze(times, volts, cal, injected_mL=None, flow_mL_min=None, flow_rel_unc=0.05,
            baseline_s=5.0, median_s=MEDIAN_S, smooth_s=SMOOTH_S, detect_sigma=3.0, min_pulse_s=2.0,
            pressure_V=None, flow_cal=None, zero_V=None, flow_smooth_s=FLOW_SMOOTH_S,
            stock_fraction=1.0):
    """Analyse one injection trace. Returns a dict of results and the processed signals.

    The flow is flow_mL_min if given (a fixed value, flow_rel_unc relative 1 sigma),
    otherwise the OA pressure sensor's pressure_V converted sample by sample with
    flow_cal (zeroed at zero_V if given) after a flow_smooth_s running mean.
    injected_mL is the volume of stock injected, stock_fraction its dye fraction
    (1 = straight dye), so the dye injected is injected_mL x stock_fraction.

    The signal is median filtered over median_s (removes bubble spikes shorter than
    about half of that) and then smoothed over smooth_s. The first baseline_s seconds
    (before injecting) give I0 and the baseline noise. The pulse is the stretch around
    the absorbance peak where the smoothed absorbance stays above the baseline noise;
    it must peak above detect_sigma times that noise and last at least min_pulse_s.
    Uncertainties are 1 sigma: calibration scatter and baseline wander are each
    treated as an offset shared by the whole pulse (a systematic error)."""
    n = len(volts)
    if n < 20 or times[-1] <= times[0]:
        raise ValueError("The trace is too short to analyse.")
    rate = (n - 1) / (times[-1] - times[0])
    filtered = median_filter(volts, 2 * round(median_s * rate / 2) + 1)
    # Bubbles: a 2 s running median. (A one-sided version that replaced only bright outliers
    # gave identical results but kept dark noise spikes on a saturated cell, so the plain
    # median is used.) remove_bubbles is kept only to count the bubbles for the diagnosis.
    if BUBBLE_MODE == "bridge":
        filtered, bubble_frac = remove_bubbles(filtered, rate, frac=0.03)
    else:
        _, bubble_frac = remove_bubbles(filtered, rate, both=True)  # count only: spikes either way
        if BUBBLE_MODE == "median":
            filtered = median_filter(filtered, 2 * round(BUBBLE_S * rate / 2) + 1)
    smooth = moving_average(filtered, max(1, round(smooth_s * rate)))

    base = [i for i in range(n) if times[i] - times[0] < baseline_s]
    if len(base) < 10 or base[-1] >= n - 10:
        raise ValueError("The baseline window must cover at least 10 samples and end "
                         "well before the trace does.")
    i0 = statistics.fmean(smooth[i] for i in base)
    if i0 <= 0:
        raise ValueError("The baseline voltage is not positive.")
    A = [math.log10(i0 / max(v, 1e-6)) for v in smooth]
    conv = [cal.fraction(a) for a in A]
    frac = [c[0] for c in conv]

    base_A = [A[i] for i in base]
    sigma_base = statistics.stdev(base_A)
    half = len(base_A) // 2
    base_drift = statistics.fmean(base_A[half:]) - statistics.fmean(base_A[:half])

    dye_injected = injected_mL * stock_fraction if injected_mL else None
    res = {
        "times": times, "volts": volts, "smooth_V": smooth, "A": A, "fraction": frac,
        "baseline_end": base[-1], "rate_Hz": rate, "I0_V": i0, "sigma_base_A": sigma_base,
        "baseline_drift_A": base_drift, "cal": cal, "injected_mL": injected_mL,
        "stock_fraction": stock_fraction, "dye_injected_mL": dye_injected,
        "flow_mL_min": flow_mL_min, "detected": False, "warnings": [], "flow_source": None,
        "zero_V": zero_V, "bubble_fraction": bubble_frac,
        "gain_mode": "dead" if i0 < DEAD_V else "low" if i0 < LOW_GAIN_V else "normal",
    }
    warn = res["warnings"].append

    # Flow over time, from the pressure sensor (shown even when a fixed flow is entered).
    if pressure_V is not None and flow_cal is not None:
        if len(pressure_V) != n:
            raise ValueError("The pressure and optical traces have different lengths.")
        p_smooth = moving_average(pressure_V, max(1, round(flow_smooth_s * rate)))
        res.update(pressure_V=pressure_V, pressure_smooth_V=p_smooth, flow_cal=flow_cal,
                   flow_series=[flow_cal.flow(v, zero_V) for v in p_smooth])
        lo, hi = flow_cal.v_range
        mean_p = statistics.fmean(p_smooth)
        if not lo - 0.05 * (hi - lo) <= mean_p <= hi + 0.05 * (hi - lo):
            warn(f"The mean OA pressure voltage {mean_p:.3f} V is outside the flow calibration "
                 f"({lo:.3f}-{hi:.3f} V), so the flow is extrapolated.")
    if flow_mL_min:
        res["flow_source"] = "entered"
    elif "flow_series" in res:
        res["flow_source"] = "OA pressure sensor"
    if abs(base_drift) > max(3 * sigma_base, 0.002):
        warn(f"Baseline drifted by {base_drift:+.4f} A within the baseline window; "
             "I0 may be off. Let the signal settle before recording.")

    if res["gain_mode"] == "dead":
        warn(f"The cell reads only {i0 * 1000:.1f} mV at baseline: too dark to use.")
    elif res["gain_mode"] == "low":
        warn(f"Low-gain mode: the cell reads {i0 * 1000:.0f} mV at baseline (normally ~1 V), so the "
             "OPT101's 1 MOhm feedback resistor isn't connected. The detection threshold is set from "
             "this trial's own noise, so detection still works; the dye amount is approximate.")
    if bubble_frac > 0.05:
        warn(f"{bubble_frac:.0%} of the samples were bubble spikes (removed by the 2 s median).")

    # Detection: a 1.5 s running mean of A must stay above detect_sigma x its baseline noise
    # for min_pulse_s. The noise is measured about a straight line through the baseline,
    # so a slow drift doesn't inflate it.
    first = base[-1] + 1
    A_det = moving_average(A, max(1, round(DETECT_S * rate)))
    bt = [times[i] for i in base]
    ba = [A_det[i] for i in base]
    mt, ma = statistics.fmean(bt), statistics.fmean(ba)
    sxx = sum((x - mt) ** 2 for x in bt)
    slope = sum((x - mt) * (y - ma) for x, y in zip(bt, ba)) / sxx if sxx else 0.0
    sigma_det = statistics.stdev([y - ma - slope * (x - mt) for x, y in zip(bt, ba)])
    threshold = max(detect_sigma * sigma_det, 0.002)
    runs, i = [], first
    while i < n:
        if A_det[i] > threshold:
            j = i
            while j + 1 < n and A_det[j + 1] > threshold:
                j += 1
            runs.append((i, j))
            i = j + 1
        else:
            i += 1
    long_runs = [r for r in runs if times[r[1]] - times[r[0]] >= min_pulse_s]
    res.update(A_detect=A_det, threshold_A=threshold, sigma_detect_A=sigma_det)
    if not long_runs:
        peak = max(range(first, n), key=A_det.__getitem__)
        res["peak_index"] = peak
        if not runs:
            warn(f"No dye pulse found: the absorbance (1.5 s mean) peaks at {A_det[peak]:.4f}, "
                 f"below the detection threshold {threshold:.4f}.")
        else:
            longest = max(times[b] - times[a] for a, b in runs)
            warn(f"No dye pulse found: the absorbance was above the threshold {threshold:.4f} for "
                 f"at most {longest:.1f} s; a dye pulse lasts at least {min_pulse_s:g} s.")
        return res
    # The first pass: the earliest long run that reaches half the tallest one. Later runs are
    # usually recirculated dye or wobble, not the bolus.
    top = max(max(A_det[r[0]:r[1] + 1]) for r in long_runs)
    a, b = next(r for r in long_runs if max(A_det[r[0]:r[1] + 1]) >= 0.5 * top)
    peak = max(range(a, b + 1), key=A.__getitem__)
    res["peak_index"] = peak

    edge = max(sigma_base, 0.0005)
    start = peak
    while start > first and A[start - 1] > edge:
        start -= 1
    end = peak
    while end < n - 1 and A[end + 1] > edge:
        end += 1
    if start == first:
        warn("Dye was already arriving when the baseline window ended. "
             "Wait longer before injecting, or shorten the baseline.")

    # Recirculation: dye reaching the tank comes back round, so the tail may sit above the
    # baseline for good. The classic indicator-dilution fix (Stewart-Hamilton): fit an
    # exponential to the first-pass washout, from 70 % down to 35 % of the peak, and
    # replace everything after that with the fitted tail, c(t_cut) x tau.
    tail = recirculation_tail(times, frac, peak, end)
    if tail:
        end = tail["cut_index"]
        res.update(tail_tau_s=tail["tau"], tail_cut_index=end, tail_c=tail["c_cut"],
                   recirculation_level=tail["plateau"])
        warn(f"Recirculation: the signal settles at {tail['plateau']:.0%} of the peak instead of "
             f"returning to baseline, so the tail after {times[end]:.1f} s is the exponential fit of "
             f"the washout (tau = {tail['tau']:.1f} s) instead of the measured signal.")
    elif end == n - 1:
        warn("The signal never returned to baseline, so the end of the pulse is cut off "
             "and the dye is underestimated. Record for longer.")

    integral = inv_slope = 0.0
    for i in range(start, end):
        dt = times[i + 1] - times[i]
        integral += 0.5 * (frac[i] + frac[i + 1]) * dt
        inv_slope += 0.5 * (1 / cal.slope_at(A[i]) + 1 / cal.slope_at(A[i + 1])) * dt
    if tail:  # the extrapolated tail: integral of c_cut exp(-(t - t_cut)/tau) dt = c_cut tau
        integral += tail["c_cut"] * tail["tau"]
        inv_slope += tail["tau"] / cal.slope_at(A[end])
    above = sum(1 for i in range(start, end + 1) if conv[i][1]) / (end - start + 1)
    if above > 0:
        warn(f"{above:.0%} of the pulse is above the calibrated range (A > {cal.max_A:.3f}), "
             "where it is clamped, so the dye is underestimated. Dilute the injected dye "
             "or extend the calibration.")

    # integral of sigma_A / slope dt for a fixed absorbance offset sigma_A
    sd_cal = (cal.sigma_A or 0.0) * inv_slope
    sd_base = sigma_base * inv_slope
    sd_integral = math.hypot(sd_cal, sd_base)
    if cal.sigma_A is None:
        warn("The calibration has fewer than 3 levels, so its scatter is unknown and left "
             "out of the uncertainty.")
    res.update(
        detected=True, start_index=start, end_index=end, integral=integral,
        sd_integral=sd_integral, sd_integral_cal=sd_cal, sd_integral_base=sd_base,
        peak_fraction=frac[peak], peak_time=times[peak], above_range=above,
    )
    if integral <= 0:
        warn("The integrated dye is not positive.")
        return res
    rel_integral = sd_integral / integral

    mean_q = 0.0
    if res["flow_source"] == "entered":
        q = [flow_mL_min] * n
        mean_q, rel_q = flow_mL_min, flow_rel_unc
    elif res["flow_source"]:
        q = res["flow_series"]
        mean_q = statistics.fmean(q[start:end + 1])
        mean_p = statistics.fmean(res["pressure_smooth_V"][start:end + 1])
        sd_q = flow_cal.sd_flow(mean_p)
        rel_q = sd_q / mean_q if mean_q > 0 else float("inf")
        res.update(mean_flow_mL_min=mean_q, sd_mean_flow=sd_q, mean_pressure_V=mean_p)
        if mean_q <= 0:
            warn("The OA pressure sensor shows no flow during the pulse: check the zero, "
                 "or enter the flow by hand.")
    if res["flow_source"] and mean_q > 0:
        # dye flow rate (mL of dye per s) = Q(t) c(t); its integral is the dye volume
        flux = [qi / 60 * ci for qi, ci in zip(q, frac)]
        vol = sum(0.5 * (flux[i] + flux[i + 1]) * (times[i + 1] - times[i]) for i in range(start, end))
        if tail:
            vol += q[end] / 60 * tail["c_cut"] * tail["tau"]
        res.update(dye_flux=flux, dye_mL=vol, sd_dye_mL=abs(vol) * math.hypot(rel_q, rel_integral))
        if dye_injected:
            r = vol / dye_injected
            res.update(recovery=r, sd_recovery=abs(r) * math.hypot(rel_q, rel_integral))
    if dye_injected:
        q_implied = dye_injected / integral * 60
        res.update(implied_flow_mL_min=q_implied, sd_implied_flow=q_implied * rel_integral)
    return res


def recirculation_tail(times, frac, peak, end, hi=0.7, lo=0.35, min_fit_s=1.0, plateau_frac=0.15):
    """If the dye doesn't wash out (the last 2 s sit above plateau_frac of the peak, or the
    pulse runs to the end of the trace), fit ln c = a - t/tau to the falling side between
    hi and lo of the peak. Returns {"cut_index", "tau", "c_cut", "plateau"} or None."""
    n, cp = len(frac), frac[peak]
    if cp <= 0:
        return None
    last = [frac[i] for i in range(n) if times[i] >= times[-1] - 2.0]
    plateau = statistics.fmean(last) / cp
    if end < n - 1 and plateau < plateau_frac:
        return None  # it washed out: use the measured signal
    i = peak
    while i < n - 1 and frac[i] > hi * cp:
        i += 1
    j = i
    while j < n - 1 and frac[j] > lo * cp:
        j += 1
    pts = [(times[k], math.log(frac[k])) for k in range(i, j + 1) if frac[k] > 0]
    if j >= n - 1 or len(pts) < 5 or times[j] - times[i] < min_fit_s:
        return None  # it never fell far enough to fit
    mt = statistics.fmean(x for x, _ in pts)
    my = statistics.fmean(y for _, y in pts)
    sxx = sum((x - mt) ** 2 for x, _ in pts)
    b = sum((x - mt) * (y - my) for x, y in pts) / sxx
    if b >= 0:
        return None
    tau = -1 / b
    return {"cut_index": j, "tau": tau, "c_cut": math.exp(my + b * (times[j] - mt)), "plateau": plateau}


# ---------- files ----------

def read_trace(path):
    """Times, voltages and OA pressure voltages (None if the trace has no pressure_V
    column) from a trial CSV with time_s and voltage_V columns."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows or "time_s" not in rows[0] or "voltage_V" not in rows[0]:
        raise ValueError(f"{Path(path).name} has no time_s and voltage_V columns.")
    pressure = [float(r["pressure_V"]) for r in rows] if "pressure_V" in rows[0] else None
    return [float(r["time_s"]) for r in rows], [float(r["voltage_V"]) for r in rows], pressure


def read_trace_zero(path):
    """The pump-off pressure zero saved with a trace (first row of pressure_zero_V), or None."""
    with open(path, newline="") as f:
        row = next(csv.DictReader(f), None)
    try:
        return float(row["pressure_zero_V"])
    except (TypeError, KeyError, ValueError):
        return None


def write_trace(path, times, volts, pressure=None, zero_V=None, extra=None):
    """Save a raw trace. The pump-off zero in use goes in the first row of pressure_zero_V,
    so re-analysing the trace later uses the same zero. extra: {column: values} for
    every other input recorded at the same time."""
    extra = extra or {}
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        head = ["time_s", "voltage_V"]
        if pressure is not None:
            head += ["pressure_V", "pressure_zero_V"]
        writer.writerow(head + list(extra))
        for i, (t, v) in enumerate(zip(times, volts)):
            row = [f"{t:.6f}", f"{v:.5f}"]
            if pressure is not None:
                row += [f"{pressure[i]:.5f}", f"{zero_V:.5f}" if i == 0 and zero_V is not None else ""]
            row += [f"{vals[i]:.5f}" for vals in extra.values()]
            writer.writerow(row)


def read_trace_inputs(path):
    """Every per-input column of a trace (all but time, voltage_V and the zero), by name."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}
    cols = [c for c in rows[0] if c not in ("time_s", "voltage_V", "pressure_zero_V")]
    return {c: [float(r[c]) for r in rows] for c in cols}


def write_processed(path, res):
    """Per-sample signals behind the result, for plotting in the report."""
    start, end = res.get("start_index", -1), res.get("end_index", -2)
    has_flow = "flow_series" in res
    flux = res.get("dye_flux")
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["time_s", "voltage_V", "filtered_V", "absorbance", "dye_fraction", "in_pulse"]
                        + (["pressure_V", "pressure_filtered_V", "flow_mL_min"] if has_flow else [])
                        + (["dye_flow_mL_s"] if flux else []))
        for i, t in enumerate(res["times"]):
            row = [f"{t:.6f}", f"{res['volts'][i]:.5f}", f"{res['smooth_V'][i]:.5f}",
                   f"{res['A'][i]:.5f}", f"{res['fraction'][i]:.6f}", int(start <= i <= end)]
            if has_flow:
                row += [f"{res['pressure_V'][i]:.5f}", f"{res['pressure_smooth_V'][i]:.5f}",
                        f"{res['flow_series'][i]:.3f}"]
            if flux:
                row.append(f"{flux[i]:.7f}")
            writer.writerow(row)


def summary_lines(res, warnings=True):
    """The result as short lines of text. Uncertainties are shown as ±2σ."""
    lines = [f"I0 = {res['I0_V']:.5f} V, baseline noise σA = {res['sigma_base_A']:.5f}, "
             f"{res['rate_Hz']:.0f} Hz"]
    if res["detected"]:
        t = res["times"]
        lines.append(f"Pulse {t[res['start_index']]:.1f}-{t[res['end_index']]:.1f} s, peak fraction "
                     f"{res['peak_fraction']:.4f} at {res['peak_time']:.1f} s")
        lines.append(f"∫c dt = {res['integral']:.4f} ± {2 * res['sd_integral']:.4f} s (±2σ; from "
                     f"calibration ± {2 * res['sd_integral_cal']:.4f}, baseline "
                     f"± {2 * res['sd_integral_base']:.4f})")
        if "mean_flow_mL_min" in res:
            zero = (f"pump-off zero {res['zero_V']:.4f} V" if res["zero_V"] is not None
                    else f"calibration zero {res['flow_cal'].v0:.4f} V")
            lines.append(f"OA flow during the pulse = {res['mean_flow_mL_min']:.1f} "
                         f"± {2 * res['sd_mean_flow']:.1f} mL/min from the pressure sensor "
                         f"(mean {res['mean_pressure_V']:.4f} V, {zero})")
        if "dye_mL" in res:
            how = (f"at {res['flow_mL_min']:g} mL/min" if res["flow_source"] == "entered"
                   else "= ∫Q(t)c(t) dt")
            lines.append(f"Dye past cell = {res['dye_mL']:.4f} ± {2 * res['sd_dye_mL']:.4f} mL "
                         f"of straight dye {how}")
        if "recovery" in res:
            stock = ("" if res["stock_fraction"] == 1 else
                     f" (= {res['dye_injected_mL']:.4f} mL straight dye)")
            lines.append(f"Recovery = {res['recovery']:.1%} ± {2 * res['sd_recovery']:.1%} "
                         f"of {res['injected_mL']:g} mL injected{stock}")
        if "implied_flow_mL_min" in res:
            lines.append(f"Flow that accounts for all the dye = {res['implied_flow_mL_min']:.2f} "
                         f"± {2 * res['sd_implied_flow']:.2f} mL/min")
    if warnings:
        lines += [f"Warning: {w}" for w in res["warnings"]]
    return lines


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("trace", help="injection trace CSV (time_s, voltage_V)")
    p.add_argument("--channel", help="A0 (OA cell) or A1 (ICA cell) (default: from the file name)")
    p.add_argument("--cal", nargs="+",
                   help=f"calibration summary CSVs (default: those in {DEFAULT_CAL_DIR.name}/)")
    p.add_argument("--injected", type=float, help="dye injected, mL")
    p.add_argument("--flow", type=float,
                   help="flow through the cell, mL/min (default: from the trace's pressure_V)")
    p.add_argument("--flow-cal", nargs="+",
                   help="flow calibration summaries (default: those in flow_calibration/flow_data/)")
    p.add_argument("--zero", type=float, help="pump-off OA pressure voltage, V (default: the calibration's)")
    p.add_argument("--stock", type=float, default=1.0,
                   help="dye fraction of what was injected (default 1 = straight dye)")
    p.add_argument("--flow-unc", type=float, default=5, help="flow uncertainty, %% (default 5)")
    p.add_argument("--baseline", type=float, default=5, help="baseline window, s (default 5)")
    args = p.parse_args()

    channel = args.channel or Path(args.trace).name.split("_")[0]
    cal = load_calibration(args.cal or default_calibration_paths(), channel)
    print(f"Calibration {channel}: {cal.describe()}")
    times, volts, pressure = read_trace(args.trace)
    flow_cal = None
    if pressure is not None:
        flow_cal = load_flow_calibration(args.flow_cal or default_flow_calibration_paths())
        print(f"Flow calibration: {flow_cal.describe()}")
    res = analyze(times, volts, cal, args.injected, args.flow, args.flow_unc / 100, args.baseline,
                  pressure_V=pressure, flow_cal=flow_cal, stock_fraction=args.stock,
                  zero_V=args.zero if args.zero is not None else read_trace_zero(args.trace))
    print("\n".join(summary_lines(res)))


if __name__ == "__main__":
    main()
