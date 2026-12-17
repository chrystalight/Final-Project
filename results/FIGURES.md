# Report figures: which script makes which figure

Run every script from the repository root, e.g. `python results/fig_bubble_detection.py`.
Each script writes its PNG into `results/` (same name as listed). Needs `numpy` and `matplotlib` only
(no scipy). All report plots use the MATLAB-default look in `results/matlab_style.py`
(`import matlab_style as ms; ms.use()`, colours `ms.BLUE`, `ms.ORANGE`, ...).

Figure numbers are those in the report's "claude tab" draft as of 16 Dec and may shift; match by
caption if they don't line up.

## Figures in the report

| Report figure (caption) | PNG | Script |
|---|---|---|
| Fig. 3 Hardware block diagram | `hardware_schematic.png` | `hardware_schematic.py` |
| Fig. "G" Workflow to calculate dye concentration | not from code (drawn by hand) | - |
| Fig. 4 / 5 Photodiode protoboard / setup | photos | - |
| Fig. 8 Flow element schematic (bore, end barbs, taps 25 mm apart, MPXV7002DP) | `fig_flow_element.png` | `fig_flow_element.py` |
| Fig. 7 Signal chain | `signal_chain.png` | `signal_chain.py` |
| Fig. 8 Optical calibration (absorbance vs dye concentration) | `fig_optical_calibration.png` | `report_figures.py` |
| Fig. 8 alternative: calibration with the fitted stray-light model (b, s, R²) | `fig_optical_fit.png` | `fig_optical_fit.py` |
| Fig. 9 Flow calibration, (a) OA, (b) ICA | `flow_calibration.png` | `flow_calibration_plot.py` |
| Fig. 10 Temperature sensor (calibration, 20-min run, scatter) | `fig_temperature.png` | `report_figures.py` |
| Fig. 11 Optical noise histograms, static / flowing | `fig_optical_noise_hist.png` (volts version: `fig_optical_noise_hist_volts.png`) | `report_figures.py` (volts: `fig_optical_noise_volts.py`) |
| Fig. 12 Power spectrum of static optical noise | `fig_optical_psd.png` | `report_figures.py` |
| Fig. "???" Bubbles in the OA cell (micro vs macro, with tube photo) | trace: `fig_bubbles_trace.png`; photo and arrows added by hand | `fig_bubbles.py` |
| Fig. 13 Optical filter chain on a bubbly injection | `fig_optical_filter_trial.png` | `report_figures.py` |
| Fig. 14 OA pressure noise and spectrum | `fig_pressure_noise.png` | `report_figures.py` |
| Fig. 15 OA flow during an injection, raw and filtered | `fig_pressure_filter_trial.png` | `report_figures.py` |
| Figs. 14 + 15 combined: pressure noise (a, b), spectrum (c), OA flow during an injection (d) | `fig_pressure_combined.png` | `report_figures.py` |
| Fig. 16 Bubble detection, (a) air in OA cell, (b) after clearing | `fig_bubble_detection.png` | `fig_bubble_detection.py` |
| Fig. 17 Priming check from pump ripple | `fig_priming.png` | `fig_priming.py` |
| Fig. 18 Injection assessment features, good vs bad | `fig_features.png` | `fig_features.py` |
| Fig. 19 Choosing the OA threshold (sweep) | `fig_threshold_fit_sweep.png` | `fig_threshold_fit_sweep.py` |
| Not in report: training and test injections on the two features, with the cuts | `fig_threshold_validation.png` | `fig_threshold_validation.py` (also prints the threshold numbers and Table 3) |
| Fig. 20 Decision rules | not from code (drawn by hand) | - |
| Fig. 23 Confusion matrix for the test session (7 / 6 / 4, as in Table 1) | `fig_confusion_test.png` | `fig_confusion_test.py` |
| Older two-panel confusion matrices (training + test) | `fig_confusion.png` | `fig_confusion.py` |
| Fig. 22 Bubble detection on the test session (5% limit) | `fig_bubble_validation.png` | `fig_bubble_validation.py` |
| Fig. 23 Sensitivity of the optical cells (being replaced by the room-light test) | `fig_sensitivity.png` | `fig_sensitivity.py` |
| Room-light test: absorbance change vs lux (scatter) | `fig_ambient_light.png` | `fig_ambient_light.py` |
| Sensor fusion map (currently not in the report) | `fusion_map.png` | `fusion_map.py` |
| Photodiode workflow, V -> I -> A -> c (horizontal, no equations) | `fig_optical_workflow.png` | `fig_optical_workflow.py` |

`report_figures.py` makes six figures in one run (the `save(fig, "...png")` calls mark each one);
edit the block just above the matching `save` line.

## Notes for editing

- No dates or trial times in figure titles or tick labels (report rule). Titles are panel letters
  only, e.g. "(a) OA cell"; the caption goes in the report.
- Real recorded data only; no simulated data in any figure.
- Shared analysis code lives in `injection_analysis.py` (calibrations, filters, features). Flow
  calibrations: OA `flow_calibration/flow_data/flow_calibration_summary_*.csv` (30 Nov, 22.6 °C),
  ICA `flow_calibration/flow_data/ica_flow_calibration_summary_*.csv` (16 Dec, 24.1 °C).
- Other scripts in this folder are older exploratory or slide figures, not used in the report.
