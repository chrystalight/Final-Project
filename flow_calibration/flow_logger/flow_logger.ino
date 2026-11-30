// Logs the three flow-loop sensors at once. Pairs with flow_calibration_gui.py.
// (The pump runs from the other Arduino; this one only reads sensors.)
//
// Wiring (Mega):
//   ADS1115 (I2C 0x48)  VDD=5V, GND, SDA=pin 20, SCL=pin 21, ADDR=GND
//   ICA pressure sensor (analog)  Vout -> ADS1115 A2, plus 5V and GND
//   OA pressure sensor: DFRobot SEN0343 (LWLP5000, +/-500 Pa, I2C 0x00)
//                       SDA -> pin 20, SCL -> pin 21 (shared with the ADS1115), 5V, GND
//   Hall flow sensor (inlet)  signal -> pin 2, red -> 5V, black -> GND
//
// Output (115200 baud):
//   "BOOT flow_logger v6"
//   "INFO ..." / "WARN ..."  what was found for each sensor
//   "READY"
//   then "<t_us>,<ica_V>,<oa_Pa>,<hall_pulses>" 100 times a second, forever:
//     ica_V        ICA sensor voltage from the ADS1115 ("nan" if it isn't found)
//     oa_Pa        OA differential pressure in Pa, not zeroed: take the zero from a
//                  pump-off trial. "nan" while the sensor isn't answering. The sensor
//                  makes a new reading every ~30 ms and repeats in between.
//     hall_pulses  Hall sensor pulses counted since boot (the GUI turns this into Hz)
//
// Only the two known addresses are ever used (no bus scan: the SEN0343 doesn't
// cope with being probed at other addresses). Nothing waits on the bus:
//   - the Wire timeout makes any stuck transfer give up after 25 ms
//   - the ADS1115 converts continuously, so the logger just reads its latest result
//   - the SEN0343 is triggered, then read on a later pass 30 ms on
// If the SEN0343 isn't answering, the logger keeps going (logging nan) and checks
// for it again every 2 s, so it can be plugged in or fixed without a reset.
//
// The SEN0343 protocol follows DFRobot's DFRobot_LWLP library (MIT licence):
// write 0xAA 0x00 0x80, wait 30 ms, read 7 bytes (status, 3 pressure bytes,
// 3 temperature bytes); pressure = fraction of full scale * 1200 Pa - 600 Pa.
//
// Requires the "Adafruit ADS1X15" library.

#include <Wire.h>
#include <Adafruit_ADS1X15.h>

const uint8_t ADS_ADDR = 0x48;
const uint8_t OA_ADDR = 0x00;            // the SEN0343's fixed address
const uint8_t ICA_ADS_CHANNEL = 2;       // ADS1115 input the ICA pressure sensor is on
const uint8_t HALL_PIN = 2;              // must be an interrupt pin: 2, 3, 18 or 19
const unsigned long PERIOD_US = 10000;   // 100 lines per second
const unsigned long OA_CONVERT_US = 30000;
const unsigned long OA_RETRY_US = 2000000;

// ADS1115 input range. GAIN_TWOTHIRDS reads the full 0-5 V a 5 V sensor can
// output, so it can't clip.
const adsGain_t ICA_GAIN = GAIN_TWOTHIRDS;
const uint16_t ADS_MUX[4] = {ADS1X15_REG_CONFIG_MUX_SINGLE_0, ADS1X15_REG_CONFIG_MUX_SINGLE_1,
                             ADS1X15_REG_CONFIG_MUX_SINGLE_2, ADS1X15_REG_CONFIG_MUX_SINGLE_3};

Adafruit_ADS1115 ads;
bool adsOk = false;

bool oaOnline = false;       // answering right now
float oaPa = 0;
bool oaWaiting = false;      // triggered, waiting for the conversion
unsigned long oaTime = 0;    // when it was triggered, or last checked for

volatile unsigned long hallPulses = 0;
void onHallPulse() { hallPulses++; }

// Ask the SEN0343 for a new reading.
void oaTrigger() {
  Wire.beginTransmission(OA_ADDR);
  Wire.write(0xAA);
  Wire.write(0x00);
  Wire.write(0x80);
  oaWaiting = Wire.endTransmission() == 0;
  oaTime = micros();
}

// Is the SEN0343 there? Only it answers reads at 0x00 (the ADS1115 answers
// *writes* to 0x00, so a write can't tell), and a read sends it no command.
bool oaProbe() {
  uint8_t n = Wire.requestFrom(OA_ADDR, (uint8_t)7);
  while (Wire.available()) Wire.read();
  return n == 7;
}

// Read the SEN0343's latest result. False if it didn't answer.
bool oaRead(float &pa) {
  if (Wire.requestFrom(OA_ADDR, (uint8_t)7) != 7) return false;
  uint8_t d[7];
  for (uint8_t i = 0; i < 7; i++) d[i] = Wire.read();
  if (d[1] == 0xFF && d[2] == 0xFF && d[3] == 0xFF) return false;  // nobody drove the bus
  unsigned long raw = ((unsigned long)d[1] << 16) | ((unsigned long)d[2] << 8) | d[3];
  pa = raw / 16777216.0 * 1200.0 - 600.0;
  return true;
}

// Called every pass; never waits.
void serviceOa() {
  unsigned long now = micros();
  if (!oaWaiting) {
    if (oaOnline) {
      oaTrigger();
    } else if (now - oaTime >= OA_RETRY_US) {  // offline: look for it every 2 s
      oaTime = now;
      if (oaProbe()) oaTrigger();
    }
    return;
  }
  if (now - oaTime < OA_CONVERT_US) return;
  float pa;
  bool ok = oaRead(pa);
  if (ok) oaPa = pa;
  if (ok != oaOnline) {
    oaOnline = ok;
    Serial.println(ok ? "INFO OA sensor: SEN0343 answering at 0x00"
                      : "WARN OA sensor: SEN0343 stopped answering - logging nan, will keep checking");
  }
  oaWaiting = false;
  if (ok) oaTrigger();  // straight on to the next reading
}

void setup() {
  Serial.begin(115200);
  Serial.println("BOOT flow_logger v6");  // bump the version whenever this sketch changes

  pinMode(HALL_PIN, INPUT_PULLUP);
  attachInterrupt(digitalPinToInterrupt(HALL_PIN), onHallPulse, FALLING);

  Wire.begin();
  Wire.setWireTimeout(25000, true);  // 25 ms: a stuck transfer gives up instead of freezing the board
  delay(100);                        // let the sensors power up

  adsOk = ads.begin(ADS_ADDR);
  if (adsOk) {
    ads.setGain(ICA_GAIN);
    ads.setDataRate(RATE_ADS1115_250SPS);
    ads.startADCReading(ADS_MUX[ICA_ADS_CHANNEL], /*continuous=*/true);
    Serial.print("INFO ICA sensor: ADS1115 A");
    Serial.println(ICA_ADS_CHANNEL);
  } else {
    Serial.println("WARN ICA sensor: ADS1115 not found at 0x48 - logging nan");
  }

  float pa;
  if (oaProbe()) {
    oaTrigger();
    delay(40);
    oaOnline = oaWaiting && oaRead(pa);
  }
  oaWaiting = false;
  oaTime = micros();
  if (oaOnline) {
    oaPa = pa;
    Serial.println("INFO OA sensor: SEN0343 at 0x00");
  } else {
    Serial.println("WARN OA sensor: SEN0343 not answering at 0x00 - logging nan, will keep checking");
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

  float icaV = adsOk ? ads.computeVolts(ads.getLastConversionResults()) : NAN;
  serviceOa();

  noInterrupts();
  unsigned long pulses = hallPulses;
  interrupts();

  Serial.print(micros());
  Serial.print(',');
  if (isnan(icaV)) Serial.print("nan");
  else Serial.print(icaV, 5);
  Serial.print(',');
  if (oaOnline) Serial.print(oaPa, 3);
  else Serial.print("nan");
  Serial.print(',');
  Serial.println(pulses);
}
