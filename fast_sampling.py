"""Record single inputs fast (~155 Hz instead of 37 Hz) to check the 15 Hz line for aliasing.

Pump on, no dye, flow steady. Uses the firmware's "R <ch> <ms>" command (one ADS1115 input
at a time), so no reflashing. Fixed wiring: A0 ICA cell, A1 OA cell, A2 OA pressure,
A3 ICA pressure. Default: 20 s each of A3, A2, A1, one after another.

    python fast_sampling.py              (finds the Arduino)
    python fast_sampling.py COM5 --seconds 30 --inputs 3 2

Files go to "steady state trial/fast_A<n>_<stamp>.csv"; then it runs
results/fast_sampling_psd.py on them. Close the injection GUI first (it holds the port)."""
import argparse
import csv
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

import serial
import serial.tools.list_ports

HERE = Path(__file__).resolve().parent
OUT = HERE / "steady state trial"
BAUD = 115200
NAMES = {0: "ICA cell", 1: "OA cell", 2: "OA pressure", 3: "ICA pressure"}


def find_port():
    words = ("arduino", "ch340", "ch341", "usb serial", "usb-serial", "cp210")
    for p in serial.tools.list_ports.comports():
        if p.vid in {0x2341, 0x2A03, 0x1A86, 0x10C4} or any(w in (p.description or "").lower() for w in words):
            return p.device
    sys.exit("No Arduino found: give the port, e.g. python fast_sampling.py COM5")


def wait_ready(ser, timeout=10):
    end = time.time() + timeout
    ser.write(b"PING\n")
    while time.time() < end:
        line = ser.readline().decode(errors="replace").strip()
        if line == "READY":
            return
        if line.startswith(("WARN", "ERR")):
            print("board:", line)
        if not line:
            ser.write(b"PING\n")
    sys.exit("The Arduino didn't answer READY. Is the injection GUI still open, or is it the wrong port?")


def record(ser, ch, seconds):
    time.sleep(0.2)
    ser.reset_input_buffer()
    ser.write(f"R {ch} {int(seconds * 1000)}\n".encode())
    end = time.time() + seconds + 10
    while True:
        if time.time() > end:
            sys.exit("No START from the board.")
        line = ser.readline().decode(errors="replace").strip()
        if line == "START":
            break
        if line.startswith("ERR"):
            sys.exit(f"board: {line}")
    rows, bad = [], 0
    while time.time() < end:
        line = ser.readline().decode(errors="replace").strip()
        if line.startswith("END"):
            break
        try:
            t_us, v = line.split(",")
            rows.append((int(t_us) / 1e6, float(v)))
        except ValueError:
            bad += 1
    if len(rows) < 100:
        sys.exit(f"Only {len(rows)} samples from A{ch}.")
    if bad:
        print(f"  ({bad} garbled lines skipped)")
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("port", nargs="?")
    ap.add_argument("--seconds", type=float, default=20)
    ap.add_argument("--inputs", type=int, nargs="+", default=[3, 2, 1], choices=[0, 1, 2, 3])
    ap.add_argument("--no-analysis", action="store_true")
    a = ap.parse_args()
    port = a.port or find_port()
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    OUT.mkdir(exist_ok=True)
    files = []
    with serial.Serial(port, BAUD, timeout=1) as ser:
        time.sleep(2)  # the Mega resets when the port opens
        wait_ready(ser)
        for ch in a.inputs:
            print(f"A{ch} ({NAMES[ch]}): recording {a.seconds:g} s ...", flush=True)
            rows = record(ser, ch, a.seconds)
            rate = (len(rows) - 1) / (rows[-1][0] - rows[0][0])
            path = OUT / f"fast_A{ch}_{stamp}.csv"
            with open(path, "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(["time_s", f"ads_A{ch}_V"])
                w.writerows((f"{t:.6f}", f"{v:.5f}") for t, v in rows)
            print(f"  {len(rows)} samples at {rate:.1f} Hz -> {path.name}")
            files.append(str(path))
    if not a.no_analysis:
        subprocess.run([sys.executable, str(HERE / "results" / "fast_sampling_psd.py"), *files], check=False)


if __name__ == "__main__":
    main()
