# MIE1050 course reference for the SimOne SAYS report

Notes from all the lecture decks in `Documents/Sensors/All Course Content/.../viewer/files/`, read 15 Dec 2026.
Each item gives the deck and slide page (`L9 p24` = "Lecture Presentation -L9 Sensor Networks.pdf", page 24)
and, where relevant, **→ how it maps to our system**. Paraphrased course notes, not copies of the slides.

> **The final report is due Wed 16 Dec 2026, 23:59** (Quercus "Project Final Report", 20 pts).

---

## 0. Source files

| Short name | File | Pages | Topic |
|---|---|---|---|
| L1 | Lecture Presentation - L1.pdf | 31 | Course intro, learning outcomes, project requirements |
| L1-B | Lecture Presentation - L1-B - MIE1050F21.pdf | 60 | Physical transduction effects |
| L2 | Lecture Presentation - 2 - Sensor Charecteristics - answers.pdf | 61 | Static and dynamic characteristics (definitions the rubric uses) |
| L4 | Lecture Presentation - L4 Linear and Non_linear Calibration.pdf | 50 | Calibration, transfer functions, piecewise, multi-dimensional |
| LO | Lecture Presentation - LO Commonly used Sensors.pdf | 112 | Pressure, flow, temperature, NDIR (optical absorption) sensors |
| L5 | Lecture Presentation -L5 - Signal aquasition and Digital Filteration 2026.pdf | 53 | Conditioning, anti-aliasing, ADC types (delta-sigma) |
| L7 | Lecture Presentation -L7 - Digital Signal Processing 2026.pdf | 67 | FIR/IIR, running average, EMA, median, Kalman |
| L8 | Lecture Presentation -L8 - Data Analysis.pdf | 72 | AI vs ML vs pattern recognition vs **heuristics**, KNN, Bayes, decision tree, RF, PCA |
| L8B | Lecture Presentation -L8B Continous Sensor Data Analytics.pdf | 58 | Streams, events, hysteresis, anomaly / change point / drift, 1D CNN |
| L9 | Lecture Presentation -L9 Sensor Networks.pdf | 87 | **Sensor fusion**: competitive/cooperative/complementary, fusion levels, outliers, Kalman, DS, architectures |
| L10 | Lecture Presentation -L10 intelligent Sensor Networks.pdf | 57 | **Intelligent sensor networks**: self-diagnostics, self-calibration, sensor-mission assignment |

Also in the folder: syllabus, reading list (Mitchell 2012 *Data Fusion: Concepts and Ideas* is the fusion text),
`kalman_fusion_gps_imu_demo.py`, `aliasing demo L7.html`, board schematics. The proposal guidance (Quercus) asks for
>1 sensor type and "a higher level decision and not just sensor readings".

---

## 1. Assignment requirements (from Quercus and L1)

**Final report must include** (Quercus): title page; problem (from proposal, updated); system description
(hardware, software, data analytics); calibration procedure and results; testing results including
**accuracy, repeatability ("reputability"), reliability, sensitivity to external stimulus**; conclusion on
performance; diagrams, images and results. 5-20 pages (Vanessa's doc).

**Rubric** (4 x 5 pts, all or nothing): system complexity (multiple sensors, data fusion, decision-making /
pattern recognition); calibration ("direct or colocation", all sensors verified); testing and validation
("can be with simulated data"); report quality (every section covered, figures labelled and clear).

**L1 p16 course project:** must apply sensor selection, digital noise filtration, calibration, data fusion and
pattern recognition. L1 p7 learning outcome 6: "Select complimentary and redundant sensors ... combine sensor
data to achieve more complex measurement tasks."

---

## 2. Vocabulary crosswalk: course term → our system

Use these exact course terms in the report.

| Course term (where) | Definition in the course | Our system |
|---|---|---|
| **Sensor = sensitive element + transducer** (L1-B p3-4) | e.g. bellows turn force into pressure, piezoresistors read the diaphragm | Flow: the printed bore is the sensitive element (flow → ΔP); the MPXV7002DP's piezoresistive diaphragm is the transducer. Optical: dye in the light path is the sensitive element; OPT101 photodiode is the transducer |
| Photovoltaic / photodiode (L1-B p23) | pn junction, photon → current | OPT101 (photodiode + transimpedance amp) |
| Piezoresistive pressure (LO p47) | excellent linearity, low hysteresis, low-cost MEMS; **disadvantage: temperature dependent** | MPXV7002DP |
| Pressure-based flow meter (LO p55-56) | ΔP across an obstruction; lecture uses Bernoulli (non-viscous) | Ours is a **laminar flow element**: viscous, Hagen-Poiseuille, ΔP ∝ μQ/D⁴. Contrast explicitly: at our Re (~13 per mL/min) viscosity dominates, so Bernoulli doesn't apply and temperature matters |
| Hall effect rotational sensor (L1-B p54-56) | magnet passing a Hall sensor | Hall flow meter (turbine) on the main line |
| NDIR (LO p105-107) | lamp → sample path → filter → detector; wavelength matched to absorption band; more absorber = less light | Our optical cell is the same architecture: red LED matched to green dye's absorption band, fixed path length, OPT101. Cite as the analogue for Beer-Lambert |
| **Direct calibration** (L4 p9) | generate the measurand, record response, control environment | Optical dilution series; flow calibration at known flows |
| **Co-reference (colocation) calibration** (L4 p10-11; L10 p8) | compare with a more accurate reference; 10:1, later 4:1 accuracy ratio; else "limited calibration" | Temperature sensor vs external thermometer (22.631 °C). Rubric word is "colocation" |
| Transfer function / inverse (L4 p13-14) | E = f(s); s = F(E) used in practice | Flow: Q = 479(V − 2.4755); optical: A → % dye |
| E = f(s) + Δe + ε (L4 p16) | systematic error removed by calibration; random noise by filtering | Frame calibration vs filtering sections with this |
| S (standard error) and R² (L4 p24-27) | S in measurand units; precision ≈ ±2S (95%) | **Report S for the flow fit, not just R² 0.966** |
| Overfitting / adjusted R² (L4 p34-36) | start linear; more parameters need more points | Justify a linear flow fit |
| **Linear piecewise approximation** (L4 p38) | knots, linear interpolation, error = max deviation δ; closer knots where more non-linear | Our optical calibration is exactly this. Sensitivity changes at each knot (L4 p40) |
| Calibrate over the range used (L4 p30) | non-linearity worst at extremes | Optical flattening above ~55% dye is outside the working range |
| **Multi-dimensional transfer function** (L4 p41-44) | sensor depends on 2 stimuli; separate into V = A(X) + f(T) | Flow Q(V, T) = Q_cal(V)·μ(T_cal)/μ(T). Our temperature dependence is through the fluid's viscosity, not the sensor |
| Calibration report contents (L4 p48-49) | header (equipment, method, date, conditions); parameters; verification: target, readings, sd of repeats, error (S, R², mean error), acceptable error | **Checklist for our calibration section** |
| Accuracy (L2 p6-7) | Accuracy₁ = bias; Accuracy₂ = bias + 3σ (99.7%) | |
| Trueness (L2 p10) | mean error vs reference (ISO 5725) | Poiseuille prediction vs measured: 2.24 vs 2.09 Pa per mL/min |
| Precision (L2 p13) | same reading for the same measurand; improved by signal processing | |
| **Repeatability** (L2 p15) | same conditions, successive measurements | Spread of repeated same-aim injections; flow cal repeats |
| **Reproducibility** (L2 p17-18) | same result after conditions change, **or across identical sensors from different batches** | **The per-print benchmark argument**: two prints of the same SimOne aren't reproducible because of print tolerance (ΔP ∝ 1/r⁴), so each needs its own expert benchmark |
| Resolution (L2 p22-23) | system resolution = ADC V/step ÷ sensor V/unit; not the ADC's resolution | Compute for ADS1115 at our PGA setting, in mL/min per step and absorbance per step |
| MDS / LDL, SNR (L2 p24-27) | smallest signal visible over noise; SNR = signal²/noise² | Our 3σ / 5σ detection threshold; minimum detectable reflux |
| Sensitivity (L2 p28) | df/dx | ~1 V/kPa (MPXV7002DP); 479 mL/min per V |
| **Selectivity / cross-sensitivity** (L2 p30-33) | response to interferents; correct with a cross-sensitivity term | Pressure flow: cross-sensitive to temperature (via viscosity). Optical: to ambient light (enclosed), LED drift, bubbles |
| Error combination (L2 p8, p33) | linear sum (uniform) vs root-sum-square (normal) | Combine calibration + temperature + ADC errors |
| Response time t90, first-order τ (L2 p37, p49-53) | photodiode example is first-order | OPT101 is fast; our time constant is the 0.5 s / 1 s filters |
| Signal chain (L2 p3; L5 p3; L7 p3) | conditioning → digitization → filtration → analysis (L2 adds feedback loops, e.g. gain) | Draw ours; the "feedback loop" box is where the gain setting lives |
| Anti-aliasing (L5 p19-23; L7 p18-22; L8B p8) | sample >2× highest frequency (5-10× in practice); **a digital filter cannot remove aliased content; anti-aliasing must be analog** | Pump ripple ~22 Hz, harmonic ~45 Hz, sampled at 37 Hz → aliases to ~15 Hz and 5-8 Hz. We confirmed it with fast sampling. Future work: analog low-pass or a faster rate |
| Delta-sigma ADC (L5 p48-54) | oversampling, 16-24 bit, averages over the sample period, relaxed anti-aliasing; slow | The ADS1115 is a 16-bit delta-sigma ADC |
| Running average frequency response (L7 p23) | nulls at f = k·fs/N | 1 s mean at 37 Hz: N = 37 puts nulls at every 1 Hz, so it suppresses the aliased ripple. Our pressure filter: 40 → 1.7 mL/min |
| **Median filter** (L7 p37) | non-linear; removes spikes and keeps edges; **use before a linear filter to reject outliers** | Exactly our optical chain: median → (bubble bridging) → 0.5 s mean |
| EMA, simplified Kalman (L7 p36, p61-64) | Kalman = EMA with gain from noise R and Q | Not used; could mention as an option |
| Filter evaluation criteria (DSP assignment) | σ_out/σ_in, lag, 10-90% rise time, frequency response, outlier response, memory/compute | Use these words when justifying our filters |
| State observer (L7 p41-45) | model + measurement estimate a hidden state | Flow from pressure + temperature is a model-based estimate of an unmeasured quantity |
| **Heuristics** (L8 p10-13) | pattern recognition where **the designer inputs predefined rules**. Their example: "any value > x is R; if R then any value > X2 is T" (ECG) | **Our classifier.** A two-level heuristic rule tree: "OA peak ≥ ⅓ expert → reached; if reached, ICA peak ≤ expert → good". Heuristics sit beside ML under Pattern Recognition in the course's AI taxonomy (L8 p10 diagram) |
| Decision tree (L8 p49-55) | flowchart; nodes = feature tests; trained greedily by information gain | Ours has the same structure but hand-set thresholds (heuristic), not trained |
| Rule beats ML (L8 p58) | UCI occupancy: random forest 97.0%, but **"the rule light > 365 lux alone scores 99.0%"** | Course evidence that a physically motivated rule can beat ML |
| **Hand-made features vs 1D CNN** (L8B p35, table) | hand-made: designed from physics, **tens of examples per class**, clear interpretability, very small compute, risk = missing the feature. CNN: hundreds to thousands of examples, harder to explain, risk = learning noise or shortcuts | **Justifies rules over ML with our 22 injections** |
| Supervised data split (L8 p22) | training / verification / test | We have no surgeon labels, so no training set exists; another reason for heuristics |
| **Three questions about a stream** (L8B p4) | 1. What is happening? (classification) 2. When? (event detection) 3. Is something changing? (change/anomaly/drift) | 1 = trainee classification, 2 = injection window / detection, 3 = condition monitoring + health |
| Processing steps (L8B p5, p58) | stream → window & segment → features → detect & classify → evaluate → deploy | Our pipeline figure |
| SNR = event size ÷ idle noise (L8B p10) | | Report injection SNR (peak A ÷ baseline σ) |
| Cross-correlation, lag (L8B p12) | how alike two sensors are when shifted | Possible: OA vs ICA lag, flow vs temperature |
| Timing / jitter (L8B p13) | timestamps needed; align different rates | We log t_us per sample |
| Window length (L8B p16) | window ≥ longest event | 20 s listen window; 5 s baseline |
| **Hysteresis thresholds** (L8B p17) | start above a high threshold, stop below a low one; **e.g. start at 5σ, stop at 2σ** of idle noise | Our K_SIGMA = 5 detection matches; pulse span could use the 2σ stop |
| **Three kinds of change** (L8B p25) | **anomaly** (one odd value; rolling z-score), **change point** (level shifts and stays; CUSUM), **drift** (slow creep; baseline tracking) | Bubble = anomaly; occlusion / pump change = change point; pump heating = drift |
| Rolling z-score (L8B p26-29; L9 p18-21) | window ~25 samples, \|x − mean\|/σ > 3 = outlier | Our 3σ / 5σ detection |
| Modified z-score (L8B p30; L9 p22) | median and MAD, robust to outliers | Option for baseline noise estimates |
| CUSUM (L8B p31-32) | S = max(0, S + x − k); alarm when S > h; k = half the shift you want to catch | Option for condition monitoring of slow flow shifts |
| Drift: track the baseline (L8B p33) | slow average, **updated only when no event is active**, subtract, then detect | Our pre-injection baseline I0, and the drift correction (quadratic detrend away from the bolus) |
| Sensor network definition (L9 p6; L10 p3) | "a group of sensors whose outputs are combined to monitor a set of physical parameters with higher accuracy and/or reliability than any individual sensor" | Use as the definition in the report |
| **Competitive / redundant** (L9 p8) | independent measurements of the same property → fault tolerance, robustness, less noise | Priming: pump ripple on **both** pressure sensors; the ≥2-sensors-agree flag rule |
| **Cooperative** (L9 p9) | two different features combined into knowledge neither gives alone (stereo vision) | Pressure + temperature → true flow; optical + benchmark → reflux judgement |
| **Complementary** (L9 p10) | independent sensors giving a more complete picture (cameras on different parts of a building) | OA cell + ICA cell + Hall on the main line: different branches of the loop |
| Fusion levels (L9 p13 figure; p14-16) | **DAI-DAO** (raw/conditioned in, data out), **DAI-FEO** (data in, features out), **FEI-FEO** (feature fusion), **FEI-DEO** (features in, decision out: "most classification systems"), **DEI-DEO** (decision fusion) | Temperature-corrected flow = DAI-DAO. Absorbance peak = DAI-FEO. Position + reflux → verdict = FEI-DEO. Combining cell-health + priming + conditions into "ready / UNVERIFIED" = DEI-DEO |
| Weighted average of redundant sensors + residual z-score (L9 p24-25) | fuse two sensors weighted by 1/σ²; residual of each from the fused value ÷ its σ; > 3 = outlier. "If the system is healthy, both residuals should be small" | Model for our two-sensor agreement check. Slide text is garbled; check the formula on the slide |
| Kalman with 2 sensors (L9 p26-32; demo .py) | predict + update with each sensor | Not used; future work |
| KNN outlier / LOF / k-means (L9 p33-40) | | We tried KNN (15-16/22); dropped |
| **Contextual methods: sensor limits** (L9 p41) | always set limits on what the sensor can provide: **range** and **rise limit**; limits can adapt to context | Cell health: dark (< 0.09 V) and saturated (> 4.0 V) = range limits; bubble jump = rise limit; expert benchmark = context-adjusted limits |
| Dempster-Shafer (L9 p43-66) | fuse unreliable / conflicting sources with belief masses and an "uncertain" mass | Optional framing for UNVERIFIED: an "uncertain" outcome instead of forcing good/bad |
| Centralized fusion (L9 p71-73) | all raw data to one processor; theoretically optimal if bandwidth and compute allow | Ours: Arduino streams raw ADC data to the laptop, which does all the fusion |
| Intelligent sensor network (L10 p3-4) | can do some of: **self-diagnostics, self-calibration**, auto compensation for cross-interference, parameter optimization, reconfiguration | We do the first three. **Use as a heading** |
| **Self-diagnostics** (L10 p5-7, p9) | "Is the output a reasonable value? Does it agree with an adjacent sensor? Is the rate of change reasonable? Is the output changing?" Examples: p6 sensor drops to 0 and stays (dead); p7 two adjacent sensors diverge; p9 noise and drift growing | **Our four health checks map one to one:** reasonable value = dark / saturated cell; agrees with adjacent = two-sensor flag rule; rate of change = bubble jump; is it changing = flat cell |
| **Self-calibration** (L10 p8) | recalculate **zero** and **span**, by built-in stimuli (direct) or comparison with other sensors (co-location) | "Zero pressure" at pump-off = self-zeroing. The expert benchmark re-sets the decision thresholds (span) per session and per print |
| Auto compensation for cross-interference (L10 p4) | | Temperature correction of the pressure flow |
| Sensor parameter optimization (L10 p10) | e.g. signal amplification | OPT101 gain setting (and the lost gain loop = future work) |
| Active vs passive (L10 p11-13) | by power, by stimulus (sends energy and reads it back), by reconfigurability | Optical cell is "active" by stimulus: it supplies its own light |

---

## 3. Lecture-by-lecture notes (beyond the crosswalk)

**L1 (intro).** Intelligent system = alters behaviour on environment or internal change (p4). "We expect a sensor
to provide an absolute truth: unachievable" (p4). Grading p29: project 50% (proposal 10, report 10, demo 30).

**L2 (characteristics).** Full static list (p4, p40): accuracy, trueness, precision, repeatability, range,
resolution, MDS, sensitivity, linearity, selectivity, hysteresis, response and recovery time. Dynamic: rise time,
overshoot, settling, damping (0.6 < ζ < 0.8 ideal, p56). Hysteresis calibration can use dx/dt (p36).
Linearity can be the minimum trueness when nothing else is known (p12).

**L4 (calibration).** Calibration challenge (p5): provide the exact measurand, hold it, control everything else.
Metre-bar history (p6-7): temperature is the classic hidden variable. Linear calibration uses 3-5 points across
10-90% of range (p29); non-linear needs 5-8 (p32). Spline vs piecewise (p39). NN as transfer function = black box
needing 100s-1000s of points (p37). Manufacturer T/RH compensation is consistent across batches, sensitivity
isn't (p45): calibrate sensitivity yourself. Uncertainty combines all error sources (p47).

**L5 (acquisition).** Instrumentation amp properties (p8). Filter types (p13). S/H, mux, ADC architectures
(p26-54). The board's ADC SNR depends on resolution, linearity, accuracy, aliasing (p33).

**L7 (DSP).** FIR vs IIR (p12-14). Running average: easy, stable FIR, memory ∝ N, slow, doesn't fix offsets
(p35). Velocity from differenced noisy position: σ_diff = √2·σ (p27); relevant if we ever differentiate a signal.
Kalman advantages / limits (p65-66).

**L8 (data analysis).** Pattern recognition = discovering regularities and using them to classify (p8). Data
analysis stages (p7): cleansing/outlier detection → transforming/labelling → modelling → decision making. Model
checklist (p68): collect data, scale, remove outliers, reduce dimensions, model, check fitness, update.
KNN needs scaled features (p29). Naive Bayes (p33-48). Entropy and information gain (p51-53). Random forest,
bootstrapping (p56-58). Curse of dimensionality (p59): data needed grows exponentially with features. Another
reason to use two features.

**L8B (continuous analytics).** Stationarity, trend and cycles (p11): our pump heating is non-stationary. Fixed
windows vs event segments (p15). Time and frequency features (p20-22). Spectrogram (p22). Evaluate on a new
session, avoid leakage (p5, p58).

**L9 (fusion).** Sensor fusion definition (p12): merge data from different sensors **or** from one sensor at
different instants, plus "related information from associated databases" for better accuracy, reliability and
more specific inferences. → The expert benchmark is that associated information. Architectures (p71-78):
centralized, decentralized, distributed, hierarchical. IoT tiers (p81-84).

**L10 (intelligent networks).** Sensor-to-mission assignment, greedy, multi-round proposal, CBBA (p16-56): not
relevant to us. Final presentations note (p57).

---

## 4. Figures and processes worth recreating for the report

Recreate them in our own style with our data. Don't paste the slides.

| # | Slide (file, page) | What it shows | Our version | Report section |
|---|---|---|---|---|
| F1 | **L9 p13** (fusion hierarchy: S1-S4 → calibration / noise filtration → data fusion → feature extraction → data fusion → output) | Fusion at 3 abstraction levels | Sensors at the bottom (OA cell, ICA cell, OA ΔP, ICA ΔP, Hall, temp) → calibration / filters → **level 1**: temp-corrected flows → **level 2**: features (absorbance peak, ripple, cell health) → **level 3**: decisions (ready, position, reflux, conditions) → output: SimOne SAYS verdict. **Best single figure for the System Complexity rubric** | Sensor fusion |
| F2 | **L9 p70** (self-driving example: FL, TL, RR, LR, C → calibration, filtering → Kalman, weighted average, NN → DS fusion → accelerate/decelerate/ESTOP) | A complete worked fusion architecture | Same layout for our demo stages; can merge with F1 | Sensor fusion |
| F3 | **L2 p3** (signal chain: sensor → conditioning → digitization → DSP → conversion → analytics → feedback loops) and **L5 p3 / L7 p3** (short chain) | The processing chain | OPT101 / MPXV7002DP → ADS1115 (16-bit ΔΣ) → Arduino 37 Hz → median/mean filters → calibration → rules; feedback arrow = gain / zero pressure | Data capture |
| F4 | **L8B p4** (three questions: what / when / changing) | Classification, event detection, change detection | Three panels from our data: trainee verdict, injection window, heating/occlusion flag | Analytics intro |
| F5 | **L8B p25** (anomaly / change point / drift) | Three kinds of change and their detectors | Bubble spike (anomaly), occlusion step (change point), heating ramp (drift), each with our detector | Health monitoring |
| F6 | **L10 p5-7** (self-diagnostic questions; dead sensor stuck at 0; two adjacent sensors diverging) | Self-diagnostics | A 2x2: dark cell, flat cell, bubble jump, sensors disagree, from real or synthetic traces | Health monitoring |
| F7 | **L8B p17** (single threshold flickers vs hysteresis 5σ start / 2σ stop) | Event detection with hysteresis | Our OA trace with the 5σ line and the detected span shaded (already close to the demo GUI tab) | Injection detection |
| F8 | **L8B p33** (drift: track the baseline, subtract, detect) | Baseline tracking | ICA trace with drift, detrended baseline, reflux peak | Data processing |
| F9 | **L8 p13 / p10** (heuristics in the AI taxonomy; ECG R-then-T rule) | Where rule-based classification sits | Small taxonomy tree with "Heuristics" highlighted next to our two-level rule tree | Classification |
| F10 | **L8B p35** (table: hand-made features vs 1D CNN) | Why not ML | Short table: our data (22 injections, no surgeon labels) vs what ML needs | Classification rationale |
| F11 | **L4 p38** (piecewise approximation with knots and δ) | Piecewise calibration | Already have optical_calibration.png; add knots and max deviation δ | Calibration |
| F12 | **L4 p26** (R² comparison panels) | Fit quality | Flow calibration with S and R² annotated | Calibration |
| F13 | **L4 p44** (zero offset vs temperature line) | Separating a second stimulus | Apparent flow vs temperature from the heating run, with the viscosity correction line | Calibration (multi-dimensional) |
| F14 | **L9 p19-20** (z-score outliers on a time series, with trend) | Rolling z-score | OA noise with 3σ flags (pairs with oa_noise_hist.png) | Data processing |
| F15 | **L8B p12** (cross-correlation between sensors, lag) | Shared information and lag | Optional: OA vs ICA, or pressure flow vs Hall | Optional |
| F16 | **L5 p19-23 / L8B p8** (aliasing) | Folding of fast signals | Already have fast_sampling_psd.png: ripple at 22 Hz folds to ~15 Hz at 37 Hz | Data processing |

---

## 5. Report writing checklist (rubric + course language)

- [ ] Define the system as an **intelligent sensor network** (L10 p3-4): self-diagnostics, self-calibration, cross-interference compensation.
- [ ] Classify each fusion as **competitive / cooperative / complementary** (L9 p8-10) and by **level** (DAI-DAO ... DEI-DEO, L9 p14-16).
- [ ] Call the classifier **heuristic pattern recognition** (L8 p13): a two-level rule tree with thresholds from the expert benchmark. Justify it with L8B p35 and L8 p58.
- [ ] Calibration section per **L4 p48-49**: equipment, method (direct / co-reference), date and conditions, transfer function, data, **S and R²**, repeat sd, acceptable error.
- [ ] Call the temperature check **co-reference (colocation)** and state the accuracy ratio between the reference thermometer and our sensor (L4 p10-11).
- [ ] Use L2 definitions for accuracy (trueness + precision), **repeatability**, **reproducibility** (the per-print benchmark argument), resolution (system, not ADC), MDS/SNR, selectivity (temperature cross-sensitivity, ambient light).
- [ ] Sensitivity to external stimulus = selectivity / cross-sensitivity: temperature (−2.3%/°C), ambient light (enclosure), bubbles, pump ripple (aliasing), LED drift (assumed 0).
- [ ] Filters justified with the DSP assignment criteria (σ_out/σ_in, lag, frequency response, outlier response). Median-before-mean is the lecture's own recommendation (L7 p37).
- [ ] Anti-aliasing limitation stated honestly (L7 p18: digital filters can't remove aliased content).
- [ ] Testing can use simulated data (rubric): the synthetic dead-ICA trial is allowed.
