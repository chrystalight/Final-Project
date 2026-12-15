# 3 Data Acquisition

![Signal chain](../../results/signal_chain.png)

**Figure 3.1.** The signal chain, laid out in the stages of L2 p3. Each sensor conditions its own signal on-chip. The four analog outputs are digitized by one ADS1115, and the Arduino Mega timestamps every pass and streams it over USB to the laptop. All processing after that is offline. Figure source: `results/signal_chain.py`.

## 3.1 Signal chain

Six sensors feed one Arduino Mega 2560 running a single firmware, `calibration_logger.ino` (v5). The same firmware recorded the optical calibration, the flow calibration checks and every injection, so the calibration and test data share one path.

- **Conditioning on the sensor.** Each OPT101 combines a photodiode with a transimpedance amplifier and outputs a voltage proportional to light. Each MPXV7002DP is a piezoresistive differential-pressure sensor with an on-chip amplifier, centred at 2.5 V for 0 Pa. The Hall sensor gives open-collector pulses, read through the Mega's pull-up. The DS18B20 digitizes temperature itself (12 bit, 0.0625 °C steps).
- **Digitization.** The four analog outputs go to one ADS1115, a 16-bit delta-sigma ADC on I²C (address 0x48), at 250 samples/s. Each input has its own programmable-gain setting, chosen as the smallest full-scale range that cannot clip:
  - optical cells: ±4.096 V, i.e. 125 µV/bit;
  - pressure sensors: ±6.144 V, i.e. 187.5 µV/bit. This covers the sensor's full 0–5 V output and matches the gain used for the flow calibration.

  Inputs are single-ended, so only the positive half of the codes is used: about 15 effective bits.
- **Direct digital inputs.** The Hall sensor is counted by an interrupt on pin 2 (falling edge). The DS18B20 is read over 1-Wire on pin 39, with a 4.7 kΩ pull-up.

## 3.2 Channel map

| Input | Sensor | Measures | Range / resolution |
|---|---|---|---|
| ADS A0 | OPT101 | ICA optical cell (dye) | ±4.096 V, 125 µV/bit |
| ADS A1 | OPT101 | OA optical cell (dye) | ±4.096 V, 125 µV/bit |
| ADS A2 | MPXV7002DP | OA branch ΔP (flow) | ±6.144 V, 187.5 µV/bit |
| ADS A3 | MPXV7002DP | ICA branch ΔP (flow) | ±6.144 V, 187.5 µV/bit |
| Mega pin 2 | Hall flow sensor | Inlet flow (pulse count) | 1 pulse |
| Mega pin 39 | DS18B20 | Tank temperature | 0.0625 °C |

The wiring was fixed for the whole project. Both LEDs, on pins 8 and 9, stay on at all times so that they are thermally settled between trials.

## 3.3 Sampling and timestamps

- **One pass per sample.** On each pass the firmware reads A0, A1, A2 and A3 in turn, setting the gain for each input before converting it. It then adds the Hall pulse count and the latest temperature, and timestamps the pass with `micros()`, measured from the start of the recording.
- **Sample rate: 37 Hz.** Across the 26 injection recordings of 1 December:
  - the pass rate was 36.9–37.0 Hz;
  - the median interval was 27.0 ms;
  - no interval exceeded 29.0 ms, so no samples were dropped.

  The 37 Hz rate is set by four single-shot conversions at 250 SPS, plus I²C and serial overhead. The Nyquist frequency is 18.5 Hz, against dye pulses lasting 5–9 s at half height. To check for aliasing of the pump line, single inputs were also recorded at about 155 Hz (`fast_sampling.py`, `results/fast_sampling_psd.png`).
- **Inputs within a pass are sequential, not simultaneous.** They are about 5 ms apart, so A3 is read roughly 15 ms after A0. This is negligible next to the seconds-long dye pulses and the 1 s pressure averaging.
- **Hall flow** is logged as a cumulative pulse count. The software turns it into a frequency over a trailing 1 s window.
- **Temperature** is the most recent DS18B20 conversion, which updates every 0.76 s. A value of −127 means no sensor answered. The DS18B20 was not connected during the 1 December injection session, so temperature comes from the 2 December long runs (Section 4.4).

## 3.4 Logging

**Serial protocol.** The laptop and board communicate at 115200 baud. The laptop sends one command per recording:

```
M 30000 0 1 2 3 99 98        (30 s; ADS inputs 0-3, 99 = Hall count, 98 = temperature)
```

The board replies `START`, then one line per pass, then `END <n>`:

```
<t_us>,<A0 V>,<A1 V>,<A2 V>,<A3 V>,<hall_pulses>,<temp °C>
```

- `PING` → `READY` checks the link.
- `R <ch> <ms>` records a single input at about 155 Hz.
- Recordings are capped at 30 minutes.
- If the reply has the wrong number of values per line, the GUI rejects the recording and names the firmware version to upload.

**Recording: `injection_gui.py`.** Each session follows the same steps:

1. With the pump off, *Zero flow* records 5 s of pressure-sensor zero for both branches.
2. With the pump on, the operator enters the injected volume and the **catheter aim** (OA, ICA or Both), then presses *Record* (30 or 60 s).
3. The first 5 s are the optical baseline (I₀). At 5.5 s the GUI prompts for the injection.
4. Live plots show the raw voltage, filtered voltage, absorbance and flow as the recording runs.

The catheter aim is entered *before* the result is seen, which makes it the ground-truth label for validation (Section 7).

Each recording produces three outputs in `injection_data/`:

- **Trace CSV**, e.g. `A1_inject_0.25mLdye_aim-OA_20261201-223640.csv`. Columns:
  - `time_s`;
  - `ads_A0_V` … `ads_A3_V`;
  - `hall_pulses`, `tank_temp_C`;
  - the selected optical and pressure inputs repeated as `voltage_V` and `pressure_V`;
  - `pressure_zero_V` (first row) and `ica_pressure_zero_V` (every row), the session's pump-off zeros.

  A 30 s recording is about 1,110 rows.
- **`_processed.csv`:** the filtered signals behind the GUI's result.
- **`injection_log_v3.csv`:** one row per analysis, with its inputs and results.

**Every input is saved on every recording, whichever cell is being analysed.** All results in this report are re-computed offline from these raw traces by `injection_analysis.py` and `results/*.py`, so any filter or threshold can be changed and re-run on the same data.

**Live interface: `demo_gui.py`.** This was built for the live demonstration and uses the same firmware and command. It streams continuously in back-to-back 1 s chunks and keeps the last 120 s. An injection is marked by a button press: the baseline is the 5 s before the press, and the GUI then listens for 20 s. The demonstration was cancelled. No report data was recorded with it, and its example trials (`demo_trials/`) are copies of `injection_gui` recordings.
