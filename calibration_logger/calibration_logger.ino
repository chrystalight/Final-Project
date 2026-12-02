// Calibration firmware for the OPT101 optical cells. Pairs with calibration_gui.py.
//
// Wiring: ADS1115 VDD=5V, GND, SDA=pin 20, SCL=pin 21, ADDR=GND (0x48)
//         ADS1115 A0 = ICA OPT101 OUT    A1 = OA OPT101 OUT      (fixed wiring)
//         ADS1115 A2 = OA pressure Vout  A3 = ICA pressure Vout
//         LEDs (with resistors) on pins 8 and 9 -> GND, always on. Never feed the OPT101s
//         more than 5 V: their output could then exceed the ADS1115's 5.3 V input limit.
//
// Serial protocol (115200 baud, newline-terminated):
//   On boot             -> "READY"
//   "PING"              -> "READY"
//   "W"                 -> DS18B20 troubleshooting: the data pin's idle level, and every
//                          pin a DS18B20 answers on (Serial Monitor, 115200, Newline)
//   "R <ch> <ms>"       -> "START", then "<t_us>,<volts>" per sample for <ms>
//                          milliseconds on ADS1115 input <ch> (0 = OA cell,
//                          1 = ICA cell, 2 = OA pressure, 3 = spare),
//                          then "END <n_samples>"
//   "M <ms> <ch> <ch>..."  -> up to 6 inputs at once, in the order listed: "START",
//                          then "<t_us>,<volts>,<volts>..." per pass, then
//                          "END <n_passes>" (e.g. "M 60000 0 2" = OA cell + OA pressure).
//                          <ch> 0-3 = ADS1115 A0-A3; 10-25 = the Mega's own pin A0-A15
//                          (analogRead, 0-5 V); 99 = Hall flow sensor pulses counted
//                          since boot (pin 2); 98 = DS18B20 tank temperature in deg C
//                          (pin 39, factory calibration, updated every 0.76 s; -127 means
//                          no sensor answered), e.g. "M 600000 0 1 2 3 99 98"
//   "B <ms>"            -> both channels at once: "START", then
//                          "<t_us>,<A0 volts>,<A1 volts>" per sample pair,
//                          then "END <n_pairs>" (each channel at ~half the rate)
//   "D <pin> <ms>"      -> troubleshooting: read the Mega's own analog pin A<pin>
//                          (analogRead, 0-5 V, 10 bit) instead of the ADS1115:
//                          "START", "<t_us>,<volts>" at 250 Hz, "END <n_samples>"
//
// On boot it prints "BOOT calibration_logger" first. If the ADS1115 isn't found,
// it prints a WARN line and still says READY, so direct pin reads work with the
// ADS1115 unplugged. An I2C timeout stops a bad SDA/SCL connection from freezing it.
//   anything else       -> "ERR <reason>"
//
// Both LEDs stay on the whole time so they are thermally settled between trials.
//
// Requires the "Adafruit ADS1X15" and "OneWire" (Paul Stoffregen) libraries.
//
// DS18B20 wiring: red -> 5V, black -> GND, yellow (data) -> pin 39, and a 4.7 kOhm
// resistor between data and 5V.

#include <Wire.h>
#include <Adafruit_ADS1X15.h>
#include <OneWire.h>

const uint8_t NUM_CHANNELS = 4;  // ADS1115 inputs A0-A3
const uint8_t NUM_LEDS = 2;
const uint8_t MAX_INPUTS = 6;     // most inputs one "M" command can record
const uint8_t DIRECT_BASE = 10;   // "M" input numbers 10+ are the Mega's own analog pins
const uint8_t HALL_INPUT = 99;    // "M" input number for the Hall flow sensor's pulse count
const uint8_t HALL_PIN = 2;       // Hall signal -> pin 2 (an interrupt pin)
const uint8_t TEMP_INPUT = 98;    // "M" input number for the DS18B20 temperature (deg C)
const uint8_t TEMP_PIN = 39;      // DS18B20 data -> pin 39, 4.7 kOhm pull-up to 5V
const unsigned long TEMP_CONVERT_MS = 760;  // 12-bit conversion takes up to 750 ms
const float TEMP_NONE = -127.0;   // reported when no sensor answers
OneWire oneWire(TEMP_PIN);
float tempC = TEMP_NONE;
unsigned long tempStartMs = 0;
volatile unsigned long hallPulses = 0;
void onHallPulse() { hallPulses++; }
const uint8_t LED_PINS[NUM_LEDS] = {8, 9};

// ADS1115 input range per input (0 = OA cell, 1 = ICA cell, 2 = OA pressure,
// 3 = spare). Use the smallest range that is still above that input's highest
// reading, or it will clip.
//   GAIN_TWOTHIRDS +/-6.144 V, GAIN_ONE +/-4.096 V, GAIN_TWO +/-2.048 V, ...
// The pressure sensor uses GAIN_TWOTHIRDS, as in flow_logger, where it was calibrated.
const adsGain_t GAINS[NUM_CHANNELS] = {GAIN_ONE, GAIN_ONE, GAIN_TWOTHIRDS, GAIN_TWOTHIRDS};

const unsigned long MAX_DURATION_MS = 1800000;  // 30 min, for long ambient/drift runs
const unsigned long DIRECT_PERIOD_US = 4000;    // direct pin reads at 250 Hz

Adafruit_ADS1115 ads;
bool adsOk = false;
char cmdBuf[32];
uint8_t cmdLen = 0;

void setup() {
  Serial.begin(115200);
  Serial.println("BOOT calibration_logger v5");  // bump when this sketch changes
  for (uint8_t i = 0; i < NUM_LEDS; i++) {
    pinMode(LED_PINS[i], OUTPUT);
    digitalWrite(LED_PINS[i], HIGH);
  }

  pinMode(HALL_PIN, INPUT_PULLUP);
  attachInterrupt(digitalPinToInterrupt(HALL_PIN), onHallPulse, FALLING);

  Wire.begin();
#if defined(WIRE_HAS_TIMEOUT)
  Wire.setWireTimeout(25000, true);  // 25 ms: a bad I2C connection fails instead of hanging forever
#endif
  adsOk = ads.begin(0x48);
  if (adsOk) {
    ads.setDataRate(RATE_ADS1115_250SPS);
  } else {
    Serial.println("WARN ADS1115 not found - check wiring and ADDR pin. Direct Arduino pin reads still work.");
  }
  Serial.println("READY");
}

void loop() {
  while (Serial.available()) {
    char c = Serial.read();
    if (c == '\n' || c == '\r') {
      if (cmdLen > 0) {
        cmdBuf[cmdLen] = '\0';
        handleCommand(cmdBuf);
        cmdLen = 0;
      }
    } else if (cmdLen < sizeof(cmdBuf) - 1) {
      cmdBuf[cmdLen++] = c;
    }
  }
}

void handleCommand(const char *cmd) {
  if (strcmp(cmd, "W") == 0) {
    scanTemp();
    return;
  }
  if (strcmp(cmd, "PING") == 0) {
    Serial.println("READY");
    return;
  }

  int channel;
  long durationMs;
  if (sscanf(cmd, "D %d %ld", &channel, &durationMs) == 2) {
    if (channel < 0 || channel >= NUM_ANALOG_INPUTS) {
      Serial.println("ERR pin out of range");
    } else if (durationMs <= 0 || (unsigned long)durationMs > MAX_DURATION_MS) {
      Serial.println("ERR duration out of range");
    } else {
      recordDirect(channel, durationMs);
    }
    return;
  }

  if ((cmd[0] == 'R' || cmd[0] == 'B' || cmd[0] == 'M') && !adsOk) {
    Serial.println("ERR ADS1115 not found - check wiring and ADDR pin, then reset the Arduino");
    return;
  }

  if (sscanf(cmd, "R %d %ld", &channel, &durationMs) == 2) {
    if (channel < 0 || channel >= NUM_CHANNELS) {
      Serial.println("ERR channel out of range");
    } else if (durationMs <= 0 || (unsigned long)durationMs > MAX_DURATION_MS) {
      Serial.println("ERR duration out of range");
    } else {
      const uint8_t chans[1] = {(uint8_t)channel};
      record(chans, 1, durationMs);
    }
    return;
  }

  if (sscanf(cmd, "B %ld", &durationMs) == 1) {
    if (durationMs <= 0 || (unsigned long)durationMs > MAX_DURATION_MS) {
      Serial.println("ERR duration out of range");
    } else {
      const uint8_t chans[2] = {0, 1};
      record(chans, 2, durationMs);
    }
    return;
  }

  int c[MAX_INPUTS];
  int got = sscanf(cmd, "M %ld %d %d %d %d %d %d", &durationMs, &c[0], &c[1], &c[2], &c[3], &c[4], &c[5]);
  if (got >= 2) {
    uint8_t chans[MAX_INPUTS];
    uint8_t count = got - 1;
    for (uint8_t i = 0; i < count; i++) {
      bool ads_in = c[i] >= 0 && c[i] < NUM_CHANNELS;
      bool mega_in = c[i] >= DIRECT_BASE && c[i] < DIRECT_BASE + NUM_ANALOG_INPUTS;
      if (!ads_in && !mega_in && c[i] != HALL_INPUT && c[i] != TEMP_INPUT) {
        Serial.println("ERR channel out of range");
        return;
      }
      chans[i] = c[i];
    }
    if (durationMs <= 0 || (unsigned long)durationMs > MAX_DURATION_MS) {
      Serial.println("ERR duration out of range");
    } else {
      record(chans, count, durationMs);
    }
    return;
  }

  Serial.println("ERR unknown command");
}

// Reads the Mega's own analog pin A<pin> (no ADS1115 involved), 0-5 V referenced to the 5 V supply.
void recordDirect(uint8_t pin, unsigned long durationMs) {
  analogRead(A0 + pin);  // discard: the first read after switching pins can be off

  Serial.println("START");
  unsigned long n = 0;
  unsigned long t0 = micros();
  unsigned long next = 0;
  unsigned long durationUs = durationMs * 1000UL;
  while (micros() - t0 < durationUs) {
    while (micros() - t0 < next) {}
    int raw = analogRead(A0 + pin);
    unsigned long t = micros() - t0;
    Serial.print(t);
    Serial.print(',');
    Serial.println(raw * (5.0 / 1023.0), 5);
    n++;
    next += DIRECT_PERIOD_US;
  }
  Serial.print("END ");
  Serial.println(n);
}

// DS18B20 (one sensor on the bus, so no ROM search): start a conversion, read it later.
void startTemp() {
  tempStartMs = millis();
  if (oneWire.reset()) {
    oneWire.skip();
    oneWire.write(0x44);  // convert T
  }
}

// True if a real DS18B20 answers on this pin: presence pulse, a scratchpad with a good
// CRC, and the config register's fixed bits (a floating pin reads all zeros, which fails).
bool ds18b20On(OneWire &ow) {
  if (!ow.reset()) return false;
  ow.skip();
  ow.write(0xBE);
  uint8_t d[9];
  for (uint8_t i = 0; i < 9; i++) d[i] = ow.read();
  return OneWire::crc8(d, 8) == d[8] && (d[4] & 0x9F) == 0x1F;
}

void scanTemp() {
  pinMode(TEMP_PIN, INPUT);
  delay(5);
  Serial.print("Pin ");
  Serial.print(TEMP_PIN);
  Serial.print(" idle level: ");
  Serial.println(digitalRead(TEMP_PIN) ? "HIGH (pull-up is there)"
                                       : "LOW (no pull-up, or data shorted to GND, or wires swapped)");
  Serial.print("DS18B20 on pin ");
  Serial.print(TEMP_PIN);
  Serial.println(ds18b20On(oneWire) ? ": yes" : ": no");
  Serial.print("DS18B20 answers on pins:");
  bool any = false;
  for (uint8_t pin = 3; pin <= 53; pin++) {
    if (pin == 8 || pin == 9 || pin == 20 || pin == 21) continue;  // LEDs, I2C
    OneWire ow(pin);
    if (ds18b20On(ow)) {
      Serial.print(' ');
      Serial.print(pin);
      any = true;
    }
    pinMode(pin, INPUT);
  }
  Serial.println(any ? "" : " none");
  for (uint8_t i = 0; i < NUM_LEDS; i++) digitalWrite(LED_PINS[i], HIGH);
  Serial.println("READY");
}

// Reads the finished conversion into tempC (TEMP_NONE if nothing answers; a reading
// that fails its CRC keeps the previous value), then starts the next one.
void readTemp() {
  if (!oneWire.reset()) {
    tempC = TEMP_NONE;
  } else {
    oneWire.skip();
    oneWire.write(0xBE);  // read scratchpad
    uint8_t d[9];
    for (uint8_t i = 0; i < 9; i++) d[i] = oneWire.read();
    if (OneWire::crc8(d, 8) == d[8]) {
      tempC = (int16_t)((d[1] << 8) | d[0]) / 16.0;  // factory calibration: 1/16 deg C per count
    }
  }
  startTemp();
}

// Reads each listed channel in turn (with its own gain) and prints one line per pass.
void record(const uint8_t *chans, uint8_t count, unsigned long durationMs) {
  for (uint8_t i = 0; i < count; i++) {
    if (chans[i] == HALL_INPUT) {
      // nothing to set up
    } else if (chans[i] == TEMP_INPUT) {
      startTemp();               // first reading before START, so every line has a real value
      delay(TEMP_CONVERT_MS);
      readTemp();
    } else if (chans[i] >= DIRECT_BASE) {
      analogRead(A0 + chans[i] - DIRECT_BASE);  // discard first read after switching pins
    } else {
      ads.setGain(GAINS[chans[i]]);
      ads.readADC_SingleEnded(chans[i]);  // discard first conversion after switching
    }
  }

  Serial.println("START");
  unsigned long n = 0;
  unsigned long t0 = micros();
  unsigned long durationUs = durationMs * 1000UL;
  float volts[MAX_INPUTS];
  while (micros() - t0 < durationUs) {
    for (uint8_t i = 0; i < count; i++) {
      if (chans[i] == TEMP_INPUT) {
        if (millis() - tempStartMs >= TEMP_CONVERT_MS) readTemp();  // ~6 ms, once per 0.76 s
        volts[i] = tempC;
      } else if (chans[i] == HALL_INPUT) {
        noInterrupts();
        volts[i] = hallPulses;
        interrupts();
      } else if (chans[i] >= DIRECT_BASE) {
        volts[i] = analogRead(A0 + chans[i] - DIRECT_BASE) * (5.0 / 1023.0);
      } else {
        ads.setGain(GAINS[chans[i]]);
        volts[i] = ads.computeVolts(ads.readADC_SingleEnded(chans[i]));  // before the gain changes again
      }
    }
    unsigned long t = micros() - t0;
    Serial.print(t);
    for (uint8_t i = 0; i < count; i++) {
      Serial.print(',');
      Serial.print(volts[i], 5);
    }
    Serial.println();
    n++;
  }
  Serial.print("END ");
  Serial.println(n);
}
