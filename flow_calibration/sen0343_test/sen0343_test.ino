// Bare-bones test for the DFRobot SEN0343 pressure sensor (I2C address 0x00).
// Prints one line every 0.2 s in the Serial Monitor (115200 baud).
//
// Wiring: sensor SDA -> pin 20, SCL -> pin 21, VCC -> 5V, GND -> GND.
// For a clean test, unplug the ADS1115 so the sensor is the only thing on SDA/SCL.
//
// Each line shows:
//   write   did the sensor accept the "take a reading" command
//   read    how many of the 7 bytes came back (7 = good, 0 = nobody answered)
//   bytes   the raw bytes (all FF = nothing is driving the bus)
//   P       pressure in Pa (not zeroed; ~0 with both ports open to air)

#include <Wire.h>

const uint8_t ADDR = 0x00;

void setup() {
  Serial.begin(115200);

  // With nothing talking, both lines should sit HIGH. A line held LOW means
  // something is pulling it down: an unpowered sensor, a short, or a wiring mistake.
  pinMode(SDA, INPUT_PULLUP);
  pinMode(SCL, INPUT_PULLUP);
  delay(5);
  Serial.print("Idle line check: SDA (pin 20) is ");
  Serial.print(digitalRead(SDA) ? "HIGH (good)" : "LOW (something is pulling it down)");
  Serial.print(", SCL (pin 21) is ");
  Serial.println(digitalRead(SCL) ? "HIGH (good)" : "LOW (something is pulling it down)");

  Wire.begin();
  Wire.setWireTimeout(25000, true);  // never hang: give up on a stuck transfer after 25 ms
  Serial.println("SEN0343 test");
}

void loop() {
  // 1. Ask for a reading.
  Wire.beginTransmission(ADDR);
  Wire.write(0xAA);
  Wire.write(0x00);
  Wire.write(0x80);
  uint8_t err = Wire.endTransmission();
  Serial.print("write: ");
  switch (err) {
    case 0: Serial.print("ok"); break;
    case 2: Serial.print("no answer (check wiring/power)"); break;
    case 3: Serial.print("command refused"); break;
    case 5: Serial.print("TIMED OUT (bus stuck: check SDA/SCL)"); break;
    default: Serial.print("error "); Serial.print(err);
  }

  delay(40);  // the sensor needs ~30 ms to measure

  // 2. Read the result: status, 3 pressure bytes, 3 temperature bytes.
  uint8_t d[7] = {0};
  uint8_t n = Wire.requestFrom(ADDR, (uint8_t)7);
  for (uint8_t i = 0; i < n && i < 7; i++) d[i] = Wire.read();
  Serial.print("   read: ");
  Serial.print(n);
  Serial.print("/7   bytes:");
  for (uint8_t i = 0; i < 7; i++) {
    Serial.print(' ');
    if (d[i] < 16) Serial.print('0');
    Serial.print(d[i], HEX);
  }

  if (n == 7) {
    unsigned long raw = ((unsigned long)d[1] << 16) | ((unsigned long)d[2] << 8) | d[3];
    float pa = raw / 16777216.0 * 1200.0 - 600.0;
    Serial.print("   P = ");
    Serial.print(pa, 2);
    Serial.print(" Pa");
  }
  if (Wire.getWireTimeoutFlag()) {
    Serial.print("   (I2C timed out)");
    Wire.clearWireTimeoutFlag();
  }
  Serial.println();
  delay(200);
}
