"""Download what the analysis needs.

By default this fetches only the public model-atmosphere grids of P.-E. Tremblay (about 49 MB), which are
not redistributed here. The SDSS spectra and the photometry used in the paper are already frozen in data/.
Use --refresh to download fresh copies of those as well; newer ZTF data releases will change the light-curve
numbers slightly, so the frozen files are what reproduce the paper exactly.
"""
import argparse
import os
import time

import requests

from paths import ARCH, SDSS, WORK

UA = {"User-Agent": "j1528-repro/1.0 (research reproduction)"}
RA, DEC = 232.03418, 21.646378
GRIDS = "https://warwick.ac.uk/fac/sci/physics/research/astro/people/tremblay/modelgrids/"
SPECTRA = {
    "spec-3949-55650-0316.fits": "https://data.sdss.org/sas/dr17/eboss/spectro/redux/v5_13_2/spectra/full/3949/spec-3949-55650-0316.fits",
    "spec-2161-53878-0003.fits": "https://data.sdss.org/sas/dr17/sdss/spectro/redux/26/spectra/full/2161/spec-2161-53878-0003.fits",
}


def get(url, path, params=None, force=False, timeout=600):
    if os.path.exists(path) and os.path.getsize(path) > 1000 and not force:
        print(f"  cached  {os.path.relpath(path)}")
        return
    t = time.time()
    r = requests.get(url, params=params, headers=UA, timeout=timeout, stream=True)
    r.raise_for_status()
    with open(path, "wb") as fo:
        for chunk in r.iter_content(1 << 20):
            fo.write(chunk)
    print(f"  fetched {os.path.relpath(path)} ({os.path.getsize(path) / 1e6:.1f} MB, {time.time() - t:.0f} s)")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--refresh", action="store_true", help="also re-download SDSS spectra and photometry")
    args = ap.parse_args()

    raw = os.path.join(WORK, "models_raw")
    os.makedirs(raw, exist_ok=True)
    print("Tremblay model grids:")
    for fn in ("he-grid_v3.tar", "grid_3d_new_v4.tar.gz"):
        get(GRIDS + fn, os.path.join(raw, fn))
    if not args.refresh:
        return

    print("SDSS DR17 spectra:")
    for fn, url in SPECTRA.items():
        get(url, os.path.join(SDSS, fn), force=True)
    print("ZTF light curves (IRSA, latest data release):")
    get("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves", os.path.join(ARCH, "ztf_lc_latest.csv"),
        params={"POS": f"CIRCLE {RA} {DEC} 0.0004", "BANDNAME": "g,r,i", "FORMAT": "csv"}, force=True)
    print("Gaia DR3 epoch photometry (VizieR I/355/epphot):")
    viz = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    get(viz, os.path.join(ARCH, "gaia_epphot_vizier.tsv"), force=True,
        params={"-source": "I/355/epphot", "-c": f"{RA} {DEC}", "-c.rs": "2", "-out.all": "1", "-out.max": "5"})
    get(viz, os.path.join(ARCH, "gaia_epphot_vizier_full.tsv"), force=True,
        params={"-source": "I/355/epphot", "-c": f"{RA} {DEC}", "-c.rs": "2",
                "-out": "TimeG,FG,e_FG,Gmag,TimeBP,BPmag,TimeRP,RPmag,RejG", "-out.max": "1000"})
    print("Pan-STARRS DR2 detections (MAST, objID 133972320341596146):")
    get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv",
        os.path.join(ARCH, "ps1_dr2_detections.csv"), force=True,
        params={"objID": 133972320341596146, "pagesize": 5000,
                "columns": "[objID,detectID,filterID,obsTime,ra,dec,psfFlux,psfFluxErr,psfQfPerfect,"
                           "infoFlag,infoFlag2,infoFlag3]"})


if __name__ == "__main__":
    main()
