# Pre-registered hypothesis for the verification of J1528+2138

The object had already been flagged by a blind, index-based search of SDSS exposures. Before the model-atmosphere
verification in this repository was run, the hypothesis and falsification criteria below were written down. The text is
verbatim. The timestamps come from the research log; they are recorded locally and are not independently verifiable.

- **Written:** 2026-12-09 12:30:30 UTC
- **Verdict recorded:** 2026-12-09 12:59:09 UTC

## Hypothesis

> The spectral change of SDSS J152808.20+213846.9 between the SDSS exposures of 2011-03-29 (H-state) and 2011-03-30 / 2006-05-23 (He-state) is a real change in the visible photospheric composition. In a two-component physical model, f x [pure-H atmosphere] + (1-f) x [He-rich atmosphere] at a common Teff and logg, plus a smooth multiplicative calibration polynomial, the visible H-atmosphere fraction f differs between the H-state and He-state exposures by more than 5 sigma (combined), with f constant within each state. Each He I line (4026, 4388, 4471, 4922, 5016, 5876, 6678), measured individually, is weaker in the H-state than in the He-state, consistent with dilution by the H-atmosphere fraction. The change is NOT reproduced by flux-calibration or continuum-slope differences, sky-subtraction residuals or moonlight, radial-velocity shifts from a close companion, or Zeeman broadening of Balmer lines in a magnetic field. The change is consistent with rotational modulation at the ZTF period of 6.107968 h.

## Falsification criteria

> Refuted, and the candidate should be rejected or explained, if any of the following holds. (1) The fitted f per exposure is consistent between states within 3 sigma, or the H-state spectrum is fitted equally well (delta chi2 < 25) by the He-state best model after allowing a smooth calibration polynomial. (2) Most He I lines (at least 5 of 7) show no anti-correlated change, or individual lines disagree in sign beyond 3 sigma. (3) A plausible change in calibration or continuum slope, sky over- or under-subtraction (solar Balmer lines in moonlit sky), or sky-line residuals can produce Balmer EW changes of at least 50% of the observed change. (4) The RV difference between the states exceeds what a single star allows and points to two stars with different spectra (a composite DA+DB binary with RV-dependent blending), or the Balmer profiles show Zeeman splitting or broadening implying B > 1 MG that changes between states. (5) A literature record shows the phenomenon was already reported (this would make it a known object, not refuted). An inconclusive verdict is required if (1)-(4) pass but phase coverage cannot exclude a chance alignment at p > 0.05.

## Verdict: inconclusive

> Falsification criteria (1)-(4) all pass decisively. (1) Physical Tremblay-grid fit: Delta f = 0.472 +/- 0.014 (32.6 sigma), stable for polynomial order, He composition and Teff/logg choice; a homogeneous DBA is worse by dchi2 397-732 per H-state exposure. (2) All 7 requested He I lines weaken in the H-state (-3.5 to -7.6 sigma each), and all Balmer lines strengthen (+7 to +11 sigma). (3) Calibration-vector line-scale structure is <= 0.4% and the maximum sky/moon fake EW is ~0.05 A, versus 6.8 A observed. (4) No significant RV difference between H and He lines or between states (2.2-2.3 sigma, precision 14-38 km/s); Zeeman B < 0.75 MG (Balmer) and < 0.2 MG (He I) at 3 sigma; reflection is excluded by colour ratios (observed r/g 0.83, i/g 0.52 vs ~3/~5). (5) Not reported in the literature: absent from Moss+2025 (7 members) and Munday+2026 (3 new). f(H) rises monotonically with rotation phase across 2006 and 2011 (8 exposures, phases 0.57-0.95) on the final ZTF+Gaia+PS1 ephemeris. However, per the pre-registered rule the verdict is INCONCLUSIVE: the pre-registered chance-alignment statistic gives p = 0.147 > 0.05 (post-hoc Spearman MC p = 0.011 for independent visit phases, 0.096 under a global phase shift). Time-resolved spectroscopy over one rotation is required.

Two notes on this record:
- The pre-registered period (6.107968 h) is the ZTF-only value from the original search. The final combined ephemeris gives 6.107962 h.
- The chance-alignment simulations used phases from a preliminary ephemeris, within 0.03 cycles of the final one. `code/synthesis.py` reproduces them as run.
