// Logs the three flow-loop sensors at once. Pairs with flow_calibration_gui.py.
// (The pump runs from the other Arduino; this one only reads sensors.)
//
// Wiring (Mega):
//   ADS1115   VDD=5V, GND, SDA=pin 20, SCL=pin 21, ADDR=GND (0x48)
//   ICA pressure sensor (analog)  Vout -> ADS1115 A2, plus 5V and GND
//   OA pressure sensor (DFRobot, I2C)  SDA -> pin 20, SCL -> pin 21 (shared with
//                                      the ADS1115), plus 5V and GND
//   Hall flow sensor (inlet)  signal -> pin 2, red -> 5V, black -> GND
//
// Output (115200 baud):
//   "BOOT flow_logger"
//   "I2C 0x48 0x.."          every address that answered on the I2C bus
//   "INFO ..." / "WARN ..."  what was found for each sensor
//   "READY"
//   then "<t_us>,<ica_V>,<oa_raw>,<hall_pulses>" 100 times a second, forever:
//     ica_V        ICA sensor voltage from the ADS1115
//     oa_raw       OA sensor reading in raw counts ("nan" if it can't be read)
//     hall_pulses  Hall sensor pulses counted since boot (the GUI turns this into Hz)
//
// The OA sensor's model isn't known yet, so it's found by its I2C address.
// Addresses 0x28 (Honeywell-style bridge sensors) and 0x6D (XGZP6897D/6847D-style)
// are read as raw counts. Any other address is reported but logs "nan" until
// a driver is added for it.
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

Adafruit_ADS1115 ads;
bool adsOk = false;

enum OaKind { OA_NONE, OA_HONEYWELL, OA_XGZP, OA_UNKNOWN };
OaKind oaKind = OA_NONE;
uint8_t oaAddr = 0;
long oaRaw = 0;
bool oaValid = false;
bool xgzpConverting = false;

volatile unsigned long hallPulses = 0;
void onHallPulse() { hallPulses++; }

void printHex(uint8_t a) {
  Serial.print("0x");
  if (a < 16) Serial.print('0');
  Serial.print(a, HEX);
}

bool i2cPresent(uint8_t addr) {
  Wire.beginTransmission(addr);
  return Wire.endTransmission() == 0;
}

void writeReg(uint8_t reg, uint8_t value) {
  Wire.beginTransmission(oaAddr);
  Wire.write(reg);
  Wire.write(value);
  Wire.endTransmission();
}

bool readRegs(uint8_t reg, uint8_t *buf, uint8_t n) {
  Wire.beginTransmission(oaAddr);
  Wire.write(reg);
  if (Wire.endTransmission() != 0) return false;
  if (Wire.requestFrom(oaAddr, n) != n) return false;
  for (uint8_t i = 0; i < n; i++) buf[i] = Wire.read();
  return true;
}

// Honeywell-style sensors: just read 2 bytes. Top 2 bits are status, the rest
// is a 14-bit bridge count. Status 0 = new reading, 2 = same as last time.
void readHoneywell() {
  if (Wire.requestFrom(oaAddr, (uint8_t)2) != 2) {
    oaValid = false;
    return;
  }
  uint8_t hi = Wire.read(), lo = Wire.read();
  uint8_t status = hi >> 6;
  if (status == 0 || status == 2) {
    oaRaw = ((long)(hi & 0x3F) << 8) | lo;
    oaValid = true;
  } else {
    oaValid = false;
  }
}

// XGZP-style sensors: start a conversion, and on a later pass, once it's
// finished, read the 24-bit signed result. Never waits, so the 100 Hz pace holds.
void serviceXgzp() {
  if (!xgzpConverting) {
    writeReg(0x30, 0x0A);  // start a combined pressure + temperature conversion
    xgzpConverting = true;
    return;
  }
  uint8_t cmd;
  if (!readRegs(0x30, &cmd, 1)) {
    oaValid = false;
    xgzpConverting = false;
    return;
  }
  if (cmd & 0x08) return;  // still converting: keep the last reading
  uint8_t b[3];
  if (readRegs(0x06, b, 3)) {
    long raw = ((long)b[0] << 16) | ((long)b[1] << 8) | b[2];
    if (raw & 0x800000L) raw -= 0x1000000L;
    oaRaw = raw;
    oaValid = true;
  } else {
    oaValid = false;
  }
  xgzpConverting = false;
}

void setup() {
  Serial.begin(115200);
  Serial.println("BOOT flow_logger");

  pinMode(HALL_PIN, INPUT_PULLUP);
  attachInterrupt(digitalPinToInterrupt(HALL_PIN), onHallPulse, FALLING);

  Wire.begin();
#if defined(WIRE_HAS_TIMEOUT)
  Wire.setWireTimeout(25000, true);  // 25 ms: a bad I2C connection fails instead of hanging forever
#endif

  // Scan the bus so we can see what's connected.
  Serial.print("I2C");
  uint8_t found = 0;
  for (uint8_t a = 1; a < 127; a++) {
    if (i2cPresent(a)) {
      Serial.print(' ');
      printHex(a);
      found++;
      bool isAds = a >= 0x48 && a <= 0x4B;
      if (!isAds && oaAddr == 0) oaAddr = a;  // first non-ADS1115 device = OA sensor
    }
  }
  if (!found) Serial.print(" none");
  Serial.println();

  adsOk = ads.begin(0x48);
  if (adsOk) {
    ads.setGain(ICA_GAIN);
    ads.setDataRate(RATE_ADS1115_250SPS);
    ads.readADC_SingleEnded(ICA_ADS_CHANNEL);  // discard the first conversion
    Serial.print("INFO ICA sensor: ADS1115 A");
    Serial.println(ICA_ADS_CHANNEL);
  } else {
    Serial.println("WARN ADS1115 not found at 0x48 - the ICA sensor will log nan");
  }

  if (oaAddr == 0) {
    oaKind = OA_NONE;
    Serial.println("WARN OA sensor: no I2C device found besides the ADS1115 - it will log nan");
  } else if (oaAddr == 0x28) {
    oaKind = OA_HONEYWELL;
    Serial.print("INFO OA sensor: ");
    printHex(oaAddr);
    Serial.println(" read as a Honeywell-style 14-bit sensor (raw counts)");
  } else if (oaAddr == 0x6D) {
    oaKind = OA_XGZP;
    Serial.print("INFO OA sensor: ");
    printHex(oaAddr);
    Serial.println(" read as an XGZP-style 24-bit sensor (raw counts)");
  } else {
    oaKind = OA_UNKNOWN;
    Serial.print("WARN OA sensor: found ");
    printHex(oaAddr);
    Serial.println(" but there's no driver for it yet - it will log nan");
  }

  Serial.print("INFO Hall sensor: pin ");
  Serial.println(HALL_PIN);
  Serial.println("READY");
}

void loop() {
  static unsigned long next = micros();
  while ((long)(micros() - next) < 0) {}
  next += PERIOD_US;
  if ((long)(micros() - next) > (long)PERIOD_US) next = micros();  // fell behind: don't burst to catch up

  float icaV = NAN;
  if (adsOk) icaV = ads.computeVolts(ads.readADC_SingleEnded(ICA_ADS_CHANNEL));

  if (oaKind == OA_HONEYWELL) readHoneywell();
  else if (oaKind == OA_XGZP) serviceXgzp();

  noInterrupts();
  unsigned long pulses = hallPulses;
  interrupts();

  unsigned long t = micros();
  Serial.print(t);
  Serial.print(',');
  if (isnan(icaV)) Serial.print("nan");
  else Serial.print(icaV, 5);
  Serial.print(',');
  if (oaValid) Serial.print(oaRaw);
  else Serial.print("nan");
  Serial.print(',');
  Serial.println(pulses);
}
