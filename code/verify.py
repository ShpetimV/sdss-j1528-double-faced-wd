"""Compare a fresh run (results/run) with the outputs behind the paper (results/reference).

Each row shows the value as quoted in the paper, the reference value and the re-run value. A row passes
when the re-run agrees with the reference within the stated tolerance. Exit code 1 if any row fails.
"""
import json
import os
import sys

import numpy as np

from paths import REFERENCE, RESULTS


def load(base, name):
    return json.load(open(os.path.join(base, name), encoding="utf-8"))


def rows(d):
    """Quantities quoted in the paper: (label, value as printed in the paper, extractor, tolerance)."""
    cf, dba, cs = d("composite_fit.json"), d("dba_rv_zeeman.json"), d("calib_sky.json")
    td, ep, sy = d("timedomain.json"), d("ephemeris_final.json"), d("synthesis.json")
    out = [
        ("best Teff (K)", "32,500", cf["best"]["Teff"], 0.5),
        ("best log g", "7.80", cf["best"]["logg"], 1e-6),
        ("chi2 of best composite fit", "23175", cf["scan"]["300"][2], 0.5),
        ("f, 2011-03-29 (H-rich)", "0.497 +- 0.010", cf["main"]["states"]["H11"][0], 2e-3),
        ("f, 2011-03-30 (He-rich)", "-0.015 +- 0.012", cf["main"]["states"]["He11"][0], 2e-3),
        ("f, 2006 visit", "0.10 +- 0.02", cf["main"]["states"]["He06"][0], 2e-3),
        ("Delta f", "0.472 +- 0.014", cf["main"]["delta_f"], 2e-3),
        ("Delta f significance (sigma)", "32.6", cf["main"]["delta_f"] / cf["main"]["delta_f_err"], 0.2),
        ("Delta f, GF21 H solution", "0.382", cf["gf21_H"]["delta_f"], 2e-3),
        ("Delta f, GF21 He solution", "0.429", cf["gf21_He"]["delta_f"], 2e-3),
        ("homogeneous DBA: total chi2", "24796 (Delta chi2 = +1621)", dba["dba"]["chi2_total"], 1.0),
        ("Zeeman 3-sigma limit, Balmer (MG)", "< 0.75", dba["zeeman"]["upper3sig"], 1e-9),
        ("Zeeman 3-sigma limit, He I (MG)", "< 0.2",
         min(b for b, x in zip(cs["zeeman_he"]["B"], cs["zeeman_he"]["dchi2"]) if b > 0 and x > 9), 1e-9),
        ("ZTF frequency (c/d)", "3.9292954 +- 0.0000037", td["f"], 2e-7),
        ("ZTF g semi-amplitude (mag)", "0.108", td["amps"]["zg"][0], 2e-3),
        ("r/g amplitude ratio", "0.83", td["amps"]["zr"][0] / td["amps"]["zg"][0], 5e-3),
        ("i/g amplitude ratio", "0.52", td["amps"]["zi"][0] / td["amps"]["zg"][0], 5e-3),
        ("HJD of g maximum", "2459500.55775(73)", ep["Tmax_hjd"], 2e-5),
        ("period (d)", "0.25449841(15)", ep["P_d"], 2e-9),
        ("period (h)", "6.107962", ep["P_h"], 2e-6),
        ("Gaia DR3 G epochs used", "46", ep["gaia_n"], 0),
        ("pre-registered window probability", "0.147", sy["p_window"], 2e-3),
        ("Spearman rho(f, brightness)", "0.95", sy["rho_obs"], 5e-3),
        ("p, independent visit phases", "0.011", sy["p_indep"], 3e-3),
        ("p, single global phase shift", "0.096", sy["p_shift"], 3e-3),
        ("light-curve amplitude per unit f (mag)", "-0.37 +- 0.03", sy["slope_dm_f"][0], 5e-3),
    ]
    for q in ep["sdss"]:
        out.append((f"phase of exposure {q['expo']}", f"{q['ph_final']:.3f}", q["ph_final"], 2e-3))
    return out


def main():
    ref = rows(lambda n: load(REFERENCE, n))
    try:
        new = rows(lambda n: load(RESULTS, n))
    except FileNotFoundError as e:
        sys.exit(f"no fresh run found ({e.filename}); run code/run_all.py first")
    width = max(len(r[0]) for r in ref)
    print(f"{'quantity':<{width}}  {'paper':>27}  {'reference':>16}  {'this run':>16}  check")
    failed = 0
    for (label, paper, a, tol), (_, _, b, _) in zip(ref, new):
        ok = (a is None and b is None) or (a is not None and b is not None and abs(float(a) - float(b)) <= tol)
        failed += not ok
        fa = "None" if a is None else f"{float(a):.12g}"
        fb = "None" if b is None else f"{float(b):.12g}"
        print(f"{label:<{width}}  {paper:>27}  {fa:>16}  {fb:>16}  {'ok' if ok else 'DIFFERS'}")
    ew_ref, ew_new = load(REFERENCE, "line_ews.json"), load(RESULTS, "line_ews.json")
    dev = max(abs(a["EW"] - b["EW"]) for a, b in zip(ew_ref, ew_new)) if len(ew_ref) == len(ew_new) else np.inf
    print(f"{'line equivalent widths (max |difference|, A)':<{width}}  {'Table/Fig. 3':>27}  "
          f"{len(ew_ref):>16}  {dev:>16.2g}  {'ok' if dev < 1e-3 else 'DIFFERS'}")
    failed += not dev < 1e-3
    print(f"\n{'ALL CHECKS AGREE' if not failed else f'{failed} CHECK(S) DIFFER'}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
