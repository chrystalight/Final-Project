// Logs the flow-loop sensors. Pairs with flow_calibration_gui.py.
// (The pump runs from the other Arduino; this one only reads sensors.)
//
// Wiring (Mega):
//   ADS1115 (I2C 0x48)  VDD=5V, GND, SDA=pin 20, SCL=pin 21, ADDR=GND
//   OA pressure sensor (analog)  Vout -> ADS1115 A2, plus 5V and GND
//   Hall flow sensor (inlet)     signal -> pin 2, red -> 5V, black -> GND
//
// Output (115200 baud):
//   "BOOT flow_logger v7"
//   "INFO ..." / "WARN ..."  what was found
//   "READY"
//   then "<t_us>,<oa_V>,<hall_pulses>" 100 times a second, forever:
//     oa_V         OA pressure sensor voltage from the ADS1115 ("nan" if it isn't found)
//     hall_pulses  Hall sensor pulses counted since boot (the GUI turns this into Hz)
//
// Nothing waits on the I2C bus: the Wire timeout makes a stuck transfer give up
// after 25 ms, and the ADS1115 converts continuously, so each line just reads
// its latest result.
//
// Requires the "Adafruit ADS1X15" library.

#include <Wire.h>
#include <Adafruit_ADS1X15.h>

const uint8_t ADS_ADDR = 0x48;
const uint8_t OA_ADS_CHANNEL = 2;       // ADS1115 input the OA pressure sensor is on
const uint8_t HALL_PIN = 2;             // must be an interrupt pin: 2, 3, 18 or 19
const unsigned long PERIOD_US = 10000;  // 100 lines per second

// ADS1115 input range. GAIN_TWOTHIRDS reads the full 0-5 V a 5 V sensor can
// output, so it can't clip.
const adsGain_t OA_GAIN = GAIN_TWOTHIRDS;
const uint16_t ADS_MUX[4] = {ADS1X15_REG_CONFIG_MUX_SINGLE_0, ADS1X15_REG_CONFIG_MUX_SINGLE_1,
                             ADS1X15_REG_CONFIG_MUX_SINGLE_2, ADS1X15_REG_CONFIG_MUX_SINGLE_3};

Adafruit_ADS1115 ads;
bool adsOk = false;

volatile unsigned long hallPulses = 0;
void onHallPulse() { hallPulses++; }

void setup() {
  Serial.begin(115200);
  Serial.println("BOOT flow_logger v7");  // bump the version whenever this sketch changes

  pinMode(HALL_PIN, INPUT_PULLUP);
  attachInterrupt(digitalPinToInterrupt(HALL_PIN), onHallPulse, FALLING);

  Wire.begin();
  Wire.setWireTimeout(25000, true);  // 25 ms: a stuck transfer gives up instead of freezing the board
  delay(100);                        // let the sensors power up

  adsOk = ads.begin(ADS_ADDR);
  if (adsOk) {
    ads.setGain(OA_GAIN);
    ads.setDataRate(RATE_ADS1115_250SPS);
    ads.startADCReading(ADS_MUX[OA_ADS_CHANNEL], /*continuous=*/true);
    Serial.print("INFO OA sensor: ADS1115 A");
    Serial.println(OA_ADS_CHANNEL);
  } else {
    Serial.println("WARN OA sensor: ADS1115 not found at 0x48 - logging nan");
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

  float oaV = adsOk ? ads.computeVolts(ads.getLastConversionResults()) : NAN;

  noInterrupts();
  unsigned long pulses = hallPulses;
  interrupts();

  Serial.print(micros());
  Serial.print(',');
  if (isnan(oaV)) Serial.print("nan");
  else Serial.print(oaV, 5);
  Serial.print(',');
  Serial.println(pulses);
}
