# Control box (pump controller)

Arduino sketch for the box that runs the pump in the SimOne flow loop (MIE 1050
Sensors final project). A **separate** Mega logs the sensors
(`flow_calibration/flow_logger`). Don't touch that code; this box only drives the pump.

## What it must do
- **Runs standalone, with no serial port.** Powered on its own, it must work with
  nothing plugged into USB. Never wait on `Serial`. Debug prints are fine, but
  nothing may depend on them.
- **Boot:** pump OFF, and the light shows a "ready" state (e.g. slow dim white
  pulse) so I can tell it's on and waiting.
- **Button press starts the trial:** the pump steps through the levels in order,
  holding each one for a fixed time. Ignore presses while it's running, and
  debounce the button.
- **The light flashes the current level's colour** so I can see which level I'm
  on from across the bench:
  1. red → 2. green → 3. yellow → 4. blue → 5. purple
- **After the last level:** pump OFF and a clear "done" light (e.g. all off, or
  slow white blink).
- **Starting over:** I power cycle the box. No reset logic or menus needed.
- Keep it simple. All tunable values (pins, pump output per level, hold time)
  go in `const`s at the top of the sketch.

## Why
I calibrate the flow sensors by timing volume collection at each pump level. I
record a trial in the logger GUI for each level and use the colour to label it,
so the colours must match the level order exactly and stay consistent between runs.

## Ask me before writing code (fill in)
- Board: ______ (Arduino model)
- Pump: driver type ______ (e.g. MOSFET PWM / motor driver / ESC), control pin ______
- Pump output per level 1–5: ______ (e.g. PWM 0–255)
- Hold time per level: ______ s. It needs to cover settling plus a ~30 s recording
  plus moving the collection cup, so it's probably 60 s or more.
- Button: pin ______, wired to GND (use INPUT_PULLUP) or to 5V?
- Light: type ______ (common-cathode/anode RGB LED on 3 PWM pins, or NeoPixel), pins ______

## Conventions
- Push every finished change to `main`. I pull on my laptop, so don't ask first.
- Before pushing, compile with the Arduino IDE's bundled `arduino-cli`
  (`%LOCALAPPDATA%/Programs/Arduino IDE/resources/app/lib/backend/resources/arduino-cli.exe`).
- You can't reach the hardware, so tell me exactly what to check when I upload it.
