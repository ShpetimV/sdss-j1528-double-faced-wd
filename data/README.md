# Input data

These are frozen copies of public archive data, retrieved on 2026-12-09 (UTC). They are kept here so that the paper's
numbers reproduce exactly; newer data releases (especially ZTF) would change the light-curve numbers slightly.
`python code/fetch_data.py --refresh` downloads fresh copies with the same queries.

| File | Source and query | SHA-256 (first 16) |
|---|---|---|
| `sdss/spec-2161-53878-0003.fits` | SDSS DR17 legacy spectrum, full (per-exposure) file: `https://data.sdss.org/sas/dr17/sdss/spectro/redux/26/spectra/full/2161/` | db2f7d39d332e3b3 |
| `sdss/spec-3949-55650-0316.fits` | SDSS DR17 BOSS spectrum, full (per-exposure) file: `https://data.sdss.org/sas/dr17/eboss/spectro/redux/v5_13_2/spectra/full/3949/` | 1d4ff0985ed72109 |
| `photometry/ztf_lc_latest.csv` | ZTF light curves, IRSA `nph_light_curves`, `POS=CIRCLE 232.03418 21.646378 0.0004`, bands g, r, i | 8dbf9393e5157ea1 |
| `photometry/gaia_epphot_vizier_full.tsv` | Gaia DR3 epoch photometry, VizieR `I/355/epphot`, 2″ cone, all epochs (used for the ephemeris and figures) | 60fd865d80101b86 |
| `photometry/gaia_epphot_vizier.tsv` | the same catalogue with `-out.max=5` (first query; used only by `timedomain.py` for a preliminary Gaia phase) | 453e5a943b152285 |
| `photometry/ps1_dr2_detections.csv` | Pan-STARRS DR2 detections, MAST, objID 133972320341596146 | cd833730724018d7 |

The model-atmosphere grids (`he-grid_v3.tar`, `grid_3d_new_v4.tar.gz`) are downloaded by `code/fetch_data.py` from
<https://warwick.ac.uk/fac/sci/physics/research/astro/people/tremblay/modelgrids/> and are not redistributed here.

## Acknowledgements for the data

- **SDSS.** Funding for the Sloan Digital Sky Survey has been provided by the Alfred P. Sloan Foundation, the participating institutions, the National Science Foundation, the U.S. Department of Energy and others; see <https://www.sdss.org/collaboration/>.
- **Gaia.** This work presents results from the European Space Agency (ESA) space mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC).
- **ZTF.** Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at Palomar Observatory as part of the Zwicky Transient Facility project, accessed through IRSA.
- **Pan-STARRS.** The Pan-STARRS1 Surveys (PS1) and the PS1 public science archive, accessed through MAST.
- **VizieR.** This research has made use of the VizieR catalogue access tool, CDS, Strasbourg, France.
