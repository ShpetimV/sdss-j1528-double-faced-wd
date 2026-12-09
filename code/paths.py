"""Repository layout shared by every analysis script."""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SDSS = os.path.join(ROOT, "data", "sdss")              # frozen SDSS DR17 spectra (inputs)
ARCH = os.path.join(ROOT, "data", "photometry")        # frozen ZTF / Gaia DR3 / Pan-STARRS photometry (inputs)
WORK = os.path.join(ROOT, "work")                      # downloaded model grids and intermediate arrays (not in git)
RESULTS = os.path.join(ROOT, "results", "run")         # outputs of a fresh run (not in git)
REFERENCE = os.path.join(ROOT, "results", "reference")  # outputs behind the numbers in the paper
PAPER = os.path.join(ROOT, "paper")

for _d in (WORK, RESULTS):
    os.makedirs(_d, exist_ok=True)
