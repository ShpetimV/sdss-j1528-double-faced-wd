# SDSS J152808.20+213846.9: a candidate double-faced white dwarf

**Status: unconfirmed candidate.** Archival evidence for hydrogen/helium switching in a hot white dwarf with a 6.108 h
photometric period. The research note is in [`paper/j1528_note.pdf`](paper/j1528_note.pdf). This repository holds
the data, the analysis code and the outputs behind every number in it.

| | |
|---|---|
| Position (J2000) | 15:28:08.19 +21:38:47.0 |
| Gaia DR3 | 1214396952063253632 (G = 18.58, parallax 1.857 ± 0.166 mas) |
| SDSS spectra | spec-2161-53878-0003 (2006), spec-3949-55650-0316 (2011) |
| Ephemeris | HJD(g max) = 2459500.55775(73) + 0.25449841(15) E  (P = 6.107962 h) |
| Atmosphere | T_eff ≈ 30 kK, log g ≈ 7.8 (M ≈ 0.5 M☉), B < 0.2 MG (He I) and < 0.75 MG (Balmer), 3σ |

![Spectra in the two states](paper/figures/fig1_spectra.png)

## The claim, in three parts

**(a) Measured from archival data**
- **The switch.** Through the same SDSS BOSS fibre, a two-component model-atmosphere fit gives a visible hydrogen-atmosphere fraction
  f = 0.497 ± 0.010 on 2011 March 29 and f = −0.015 ± 0.012 on the next night, 0.94 d later (night-to-night jump 0.512 ± 0.016).
  Against the combined He-rich visits (2006 May 23, f = 0.10 ± 0.02, and 2011 March 30), the shift is Δf = 0.472 ± 0.014 (32.6σ).
- **Line by line.** All nine He I lines weaken in the H-rich state, eight of them at ≥ 3.5σ. All four Balmer lines strengthen, by 7–11σ. A homogeneous DBA atmosphere is worse by Δχ² = +1621.
- **The period.** A 6.108 h period is coherent from 2010 to 2025 in ZTF, Gaia DR3 and Pan-STARRS. Its colour ratios (r/g = 0.83, i/g = 0.52) match a composition modulation.
- **Alternatives excluded.** Flux calibration, sky and moonlight, Zeeman splitting, eclipses and reflection are each ruled out quantitatively.

**(b) Favoured interpretation.** A rotating white dwarf with an H-rich region that supplies ≥ 57% of the visible
flux near maximum light, and a He-rich region that dominates for at least 40% of the rotation.

**(c) What is not established.** Only three spectroscopic visits exist. On the ephemeris, f rises toward maximum
light in both 2006 and 2011, but the visits cover rotation phases 0.57–0.95 only. The chance probability of the pre-registered phase test is
**p = 0.147**, above the 0.05 threshold set before the analysis, so phase-locking is *not* established
([`preregistration.md`](preregistration.md)).

![Folded light curve and visible H fraction](paper/figures/fig2_phase.png)

## What would settle it

One continuous spectroscopic sequence of at least 6.5 h (one rotation plus overlap) settles it. It needs 3700–7000 Å coverage, R ≥ 1500
and S/N ≥ 20 per Å at 4500 Å in exposures of ≤ 900 s. That is one night on a 4-m telescope (for example WHT/ISIS, ~720 s per spectrum). From La Palma,
Kitt Peak or Maunakea the window is mid-April to early June 2027. The ephemeris is good to ±2 min in 2027.
The criteria below were stated before any new data exist:
- **Confirmed** if f is modulated at the photometric period with amplitude > 5σ, peaks within ±0.05 cycles of maximum light, repeats in a second cycle, and no radial-velocity orbit is seen.
- **Refuted** if f stays constant over a full cycle, if the spectral changes are uncorrelated with phase over two cycles, or if a binary orbit whose blended lines mimic the change is found.

If you can observe it, or see a flaw, please [open an issue](../../issues) on this repository.

## What is new and what is not

The photometric period is **already catalogued**: Gaia DR3 short-timescale variability and VSX give P = 0.254501 d.
What we did not find in the literature is the spectroscopic H/He switching and its phasing. We searched ADS full text and arXiv
under every designation, ran a VizieR cone search, and checked the member lists of Moss et al. (2025) and Munday et al. (2026).
The star's discordant historical types (DB, DBA, DBH:) fit spectra taken at different rotation phases.

## Reproduce everything

```
python -m pip install -r requirements.txt
python code/run_all.py
```

`run_all.py` downloads the public model-atmosphere grids of P.-E. Tremblay (about 49 MB, not redistributed here). It then re-runs
the analysis from the frozen input data in `data/` and finishes with `code/verify.py`, which compares every value quoted
in the paper against the reference outputs. The whole run takes about two minutes on a laptop. Logs go to `results/run/logs/`.

| Step | What it does |
|---|---|
| `extract_exposures.py` | per-exposure spectra from the SDSS DR17 files, line equivalent widths, moon geometry |
| `prepare_models.py` | unpacks the ⟨3D⟩ pure-H DA grid and 1D He-rich grid, resamples to a common log-λ grid |
| `composite_fit.py` | f·DA + (1−f)·DB fit with common T_eff/log g, f and velocity free per exposure, plus robustness variants |
| `dba_rv_zeeman.py` | homogeneous DBA alternative, separate H/He radial velocities, injection tests, Zeeman limit (Balmer) |
| `calib_sky.py` | calibration-vector and sky/moonlight diagnostics, Zeeman limit (He I) |
| `timedomain.py` | ZTF period, harmonics, aliases, seasonal O−C, Gaia and Pan-STARRS phasing |
| `ephemeris_final.py` | combined ephemeris and the rotation phase of each SDSS exposure |
| `synthesis.py` | chance-alignment probabilities, colour-ratio models, amplitude per unit f |
| `followup_etc.py` | 2027 phase errors and exposure-time estimates |
| `make_figures.py` | Figures 1–3 of the note |
| `checks/` | optional live-archive checks (neighbours and SED, VizieR all-catalogue search) |

`results/reference/` holds the outputs behind the paper, with their console logs. A fresh run writes to `results/run/`
(git-ignored), so the two can be compared directly.

## Repository layout

```
paper/        research note (LaTeX source, PDF, figures)
data/         frozen public input data and their provenance (data/README.md)
code/         analysis scripts, run_all.py, verify.py
results/      reference outputs behind the paper
preregistration.md   hypothesis and falsification criteria, written before the verification analysis
```

## How it was found, and how the analysis was done

The object was flagged by a blind search of individual SDSS exposures of white dwarfs for extreme H/He line changes.
That search covered 144,346 exposures of 14,807 objects, and J1528+2138 was the only new object that passed every cut.
The search and the analysis here were carried out with an AI research assistant (Claude, via Claude Code), and every
step has been checked and re-run. The search pipeline itself is not part of this repository. The claim stands on
the public data and the code here.

## Citation and licence

Please cite the research note (see [`CITATION.cff`](CITATION.cff)). Code: MIT licence ([`LICENSE`](LICENSE)).
The text and figures of the note are CC BY 4.0. The input data come from SDSS, Gaia (ESA), ZTF, Pan-STARRS and
VizieR, and remain under the terms of those archives. Please acknowledge them as described in `data/README.md`.
