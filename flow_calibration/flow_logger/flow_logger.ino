// Logs the three flow-loop sensors at once. Pairs with flow_calibration_gui.py.
// (The pump runs from the other Arduino; this one only reads sensors.)
//
// Wiring (Mega):
//   ADS1115   VDD=5V, GND, SDA=pin 20, SCL=pin 21, ADDR=GND (0x48)
//   ICA pressure sensor (analog)  Vout -> ADS1115 A2, plus 5V and GND
//   OA pressure sensor: DFRobot SEN0343 (LWLP5000, +/-500 Pa differential, I2C)
//                       SDA -> pin 20, SCL -> pin 21 (shared with the ADS1115), 5V, GND
//   Hall flow sensor (inlet)  signal -> pin 2, red -> 5V, black -> GND
//
// Output (115200 baud):
//   "BOOT flow_logger"
//   "I2C 0x48 ..."           every address from 0x01 up that answered on the I2C bus
//   "INFO ..." / "WARN ..."  what was found for each sensor
//   "READY"
//   then "<t_us>,<ica_V>,<oa_Pa>,<hall_pulses>" 100 times a second, forever:
//     ica_V        ICA sensor voltage from the ADS1115
//     oa_Pa        OA differential pressure in Pa ("nan" if it can't be read).
//                  Not zeroed: take the zero from a pump-off trial.
//                  The sensor makes a new reading every ~30 ms, so it updates
//                  ~30 times a second and repeats in between.
//     hall_pulses  Hall sensor pulses counted since boot (the GUI turns this into Hz)
//
// The SEN0343 sits at I2C address 0x00. That's the "general call" address, which
// normal I2C scanners skip, and the ADS1115 also answers writes to it. So the
// sensor is found by reading from 0x00 (only the SEN0343 answers reads there).
// The protocol follows DFRobot's DFRobot_LWLP library (MIT licence): write
// 0xAA 0x00 0x80, wait 30 ms, read 7 bytes (status, 3 pressure bytes, 3 temperature
// bytes); pressure = fraction of full scale * 1200 Pa - 600 Pa.
//
// Nothing waits on the I2C bus without a time limit: the ADS1115 runs in
// continuous mode (the logger just picks up its latest result), and the Wire
// timeout stops a stuck bus from freezing the board. Each startup step is
// printed as it happens, so if the board ever does freeze, the last line in the
// GUI shows where.
//
// Requires the "Adafruit ADS1X15" library.

#include <Wire.h>
#include <Adafruit_ADS1X15.h>

const uint8_t ICA_ADS_CHANNEL = 2;      // ADS1115 input the ICA pressure sensor is on
const uint8_t HALL_PIN = 2;             // must be an interrupt pin: 2, 3, 18 or 19
const unsigned long PERIOD_US = 10000;  // 100 lines per second

// ADS1115 input range. GAIN_TWOTHIRDS reads the full 0-5 V a 5 V sensor can
// output, so it can't clip.
const adsGain_t ICA_GAIN = GAIN_TWOTHIRDS;
const uint16_t ADS_MUX[4] = {ADS1X15_REG_CONFIG_MUX_SINGLE_0, ADS1X15_REG_CONFIG_MUX_SINGLE_1,
                             ADS1X15_REG_CONFIG_MUX_SINGLE_2, ADS1X15_REG_CONFIG_MUX_SINGLE_3};

const uint8_t LWLP_ADDR = 0x00;
const unsigned long LWLP_CONVERT_US = 30000;  // wait this long after triggering a reading

Adafruit_ADS1115 ads;
bool adsOk = false;

bool oaFound = false;
bool oaValid = false;
float oaPa = 0;
bool lwlpConverting = false;
unsigned long lwlpStarted = 0;

volatile unsigned long hallPulses = 0;
void onHallPulse() { hallPulses++; }

void say(const char *text) {
  Serial.println(text);
  Serial.flush();  // make sure it's sent before the next step, in case that step freezes
}

void printHex(uint8_t a) {
  Serial.print("0x");
  if (a < 16) Serial.print('0');
  Serial.print(a, HEX);
}

bool lwlpTrigger() {
  Wire.beginTransmission(LWLP_ADDR);
  Wire.write(0xAA);
  Wire.write(0x00);
  Wire.write(0x80);
  bool ok = Wire.endTransmission() == 0;
  lwlpConverting = ok;
  lwlpStarted = micros();
  return ok;
}

// Read the result of the last trigger. Returns false if the sensor didn't answer.
bool lwlpRead(float &pa) {
  uint8_t d[7];
  if (Wire.requestFrom(LWLP_ADDR, (uint8_t)7) != 7) return false;
  for (uint8_t i = 0; i < 7; i++) d[i] = Wire.read();
  if (d[1] == 0xFF && d[2] == 0xFF && d[3] == 0xFF) return false;  // nobody drove the bus
  // DFRobot's library uses the top 14 bits; the full 24 bits are the same
  // fraction of full scale with finer steps.
  unsigned long raw = ((unsigned long)d[1] << 16) | ((unsigned long)d[2] << 8) | d[3];
  pa = raw / 16777216.0 * 1200.0 - 600.0;
  return true;
}

// Never waits: triggers a reading, then picks it up on a pass 30 ms later.
void serviceLwlp() {
  if (!lwlpConverting) {
    lwlpTrigger();
    return;
  }
  if (micros() - lwlpStarted < LWLP_CONVERT_US) return;
  float pa;
  oaValid = lwlpRead(pa);
  if (oaValid) oaPa = pa;
  lwlpTrigger();
}

// A chip interrupted mid-transfer (e.g. by an Arduino reset) can be left holding
// SDA low, which blocks the whole bus until it loses power. Clocking SCL up to 16
// times lets it finish its byte and let go; a STOP then puts the bus back to idle.
void checkBus() {
  pinMode(SDA, INPUT_PULLUP);
  pinMode(SCL, INPUT_PULLUP);
  delayMicroseconds(10);
  if (digitalRead(SCL) == LOW) {
    say("WARN I2C bus stuck: SCL (pin 21) is held low - check for a short to GND or a miswired module, then unplug the USB to power-cycle");
    return;
  }
  if (digitalRead(SDA) == HIGH) {
    say("INFO I2C bus OK");
    return;
  }
  for (uint8_t i = 0; i < 16 && digitalRead(SDA) == LOW; i++) {
    pinMode(SCL, OUTPUT);
    digitalWrite(SCL, LOW);
    delayMicroseconds(10);
    pinMode(SCL, INPUT_PULLUP);
    delayMicroseconds(10);
  }
  // STOP: SDA goes low-to-high while SCL is high.
  pinMode(SDA, OUTPUT);
  digitalWrite(SDA, LOW);
  delayMicroseconds(10);
  pinMode(SDA, INPUT_PULLUP);
  delayMicroseconds(10);
  if (digitalRead(SDA) == HIGH) {
    say("INFO I2C bus was stuck (SDA held low); freed it");
  } else {
    say("WARN I2C bus stuck: SDA (pin 20) is held low - check for a short to GND, then unplug the USB to power-cycle");
  }
}

void setup() {
  Serial.begin(115200);
  say("BOOT flow_logger v5 (I2C bus check)");  // bump the version whenever this sketch changes

  pinMode(HALL_PIN, INPUT_PULLUP);
  attachInterrupt(digitalPinToInterrupt(HALL_PIN), onHallPulse, FALLING);

  delay(100);  // let the sensors power up
  say("INFO checking the I2C bus...");
  checkBus();

  Wire.begin();
#if defined(WIRE_HAS_TIMEOUT)
  Wire.setWireTimeout(25000, true);  // 25 ms: a bad I2C connection fails instead of hanging forever
  Wire.clearWireTimeoutFlag();
#endif

  say("INFO scanning I2C...");
  Serial.print("I2C");
  uint8_t found = 0;
  bool timedOut = false;
  for (uint8_t a = 1; a < 127; a++) {
    Wire.beginTransmission(a);
    if (Wire.endTransmission() == 0) {
      Serial.print(' ');
      printHex(a);
      found++;
    }
#if defined(WIRE_HAS_TIMEOUT)
    if (Wire.getWireTimeoutFlag()) {  // the bus isn't working: don't spend seconds timing out on every address
      timedOut = true;
      break;
    }
#endif
  }
  if (timedOut) Serial.print(" (stopped: the bus timed out)");
  else if (!found) Serial.print(" none");
  Serial.println();
  Serial.flush();
  if (timedOut) {
    say("WARN I2C isn't working: check SDA (pin 20) and SCL (pin 21) wiring, and that the ADS1115 has 5V and GND. Unplug the USB to power-cycle, then reconnect");
  }

  say("INFO starting ADS1115...");
  adsOk = ads.begin(0x48);
  if (adsOk) {
    ads.setGain(ICA_GAIN);
    ads.setDataRate(RATE_ADS1115_250SPS);
    ads.startADCReading(ADS_MUX[ICA_ADS_CHANNEL], /*continuous=*/true);
    Serial.print("INFO ICA sensor: ADS1115 A");
    Serial.println(ICA_ADS_CHANNEL);
  } else {
    Serial.println("WARN ADS1115 not found at 0x48 - the ICA sensor will log nan");
  }
  Serial.flush();

  // Look for the SEN0343: trigger a reading and see if anything answers a read.
  say("INFO looking for the OA sensor at 0x00...");
  // First just ask for a read at 0x00 (the ADS1115 ignores reads there), so no
  // command goes out on the general-call address unless the SEN0343 is really there.
  float pa;
  oaFound = Wire.requestFrom(LWLP_ADDR, (uint8_t)7) == 7;
  while (Wire.available()) Wire.read();
  if (oaFound) {
    lwlpTrigger();
    delay(40);
    oaFound = lwlpRead(pa);
  }
  lwlpConverting = false;
  if (oaFound) {
    oaPa = pa;
    oaValid = true;
    Serial.print("INFO OA sensor: SEN0343 at 0x00, reading ");
    Serial.print(pa, 2);
    Serial.println(" Pa (not zeroed)");
  } else {
    Serial.println("WARN OA sensor: SEN0343 didn't answer at 0x00 - check its wiring. It will log nan");
  }

  Serial.print("INFO Hall sensor: pin ");
  Serial.println(HALL_PIN);
  say("READY");
}

void loop() {
  static unsigned long next = micros();
  while ((long)(micros() - next) < 0) {}
  next += PERIOD_US;
  if ((long)(micros() - next) > (long)PERIOD_US) next = micros();  // fell behind: don't burst to catch up

  float icaV = NAN;
  if (adsOk) icaV = ads.computeVolts(ads.getLastConversionResults());  // continuous mode: never waits

  if (oaFound) serviceLwlp();

  noInterrupts();
  unsigned long pulses = hallPulses;
  interrupts();

  unsigned long t = micros();
  Serial.print(t);
  Serial.print(',');
  if (isnan(icaV)) Serial.print("nan");
  else Serial.print(icaV, 5);
  Serial.print(',');
  if (oaValid) Serial.print(oaPa, 3);
  else Serial.print("nan");
  Serial.print(',');
  Serial.println(pulses);
}
