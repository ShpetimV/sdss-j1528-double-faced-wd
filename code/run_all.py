"""Re-run the whole J1528+2138 analysis from the frozen public data, then compare with the paper.

    python code/run_all.py

Takes a few minutes on a laptop, plus a one-off ~49 MB download of the Tremblay model grids.
Each step's console output is saved to results/run/logs/<step>.log.
"""
import os
import subprocess
import sys
import time

from paths import RESULTS

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = [
    ("fetch_data", "download the public model-atmosphere grids"),
    ("extract_exposures", "per-exposure SDSS spectra, line equivalent widths, moon geometry"),
    ("prepare_models", "unpack and resample the DA and He-rich grids"),
    ("composite_fit", "f*DA + (1-f)*DB fit: common Teff/log g, f per exposure"),
    ("dba_rv_zeeman", "homogeneous DBA alternative, two-component RVs, Zeeman limit (Balmer)"),
    ("calib_sky", "calibration vectors, sky/moon diagnostics, Zeeman limit (He I)"),
    ("timedomain", "ZTF period, harmonics, aliases, O-C, Gaia and Pan-STARRS phasing"),
    ("ephemeris_final", "combined ephemeris and SDSS rotation phases"),
    ("synthesis", "chance-alignment probabilities, colour ratios, amplitude per unit f"),
    ("followup_etc", "2027 phase errors and exposure-time estimates"),
    ("make_figures", "Figures 1-3"),
    ("verify", "compare this run with the reference outputs and the paper"),
]


def main():
    logs = os.path.join(RESULTS, "logs")
    os.makedirs(logs, exist_ok=True)
    for name, what in STEPS:
        t = time.time()
        print(f"[{name}] {what} ...", flush=True)
        with open(os.path.join(logs, f"{name}.log"), "w", encoding="utf-8") as log:
            proc = subprocess.run([sys.executable, os.path.join(HERE, f"{name}.py")], cwd=HERE,
                                  stdout=log, stderr=subprocess.STDOUT, text=True)
        if proc.returncode != 0:
            print(f"  FAILED after {time.time() - t:.0f} s; see results/run/logs/{name}.log")
            sys.exit(proc.returncode)
        print(f"  done in {time.time() - t:.0f} s")
    print(open(os.path.join(logs, "verify.log"), encoding="utf-8").read())


if __name__ == "__main__":
    main()
