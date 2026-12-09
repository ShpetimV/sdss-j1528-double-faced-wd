"""Figures 1-3 of the J1528+2138 research note, written to paper/figures/ (300-dpi PNG and PDF).

    python code/make_figures.py              # from a fresh run (results/run)
    python code/make_figures.py --reference  # from the outputs behind the paper (results/reference)

Fig. 1 needs the prepared spectra and model grids in work/ (run_all.py makes them).
"""
import json
import os
import sys

import numpy as np

from paths import ARCH, PAPER, REFERENCE, RESULTS  # noqa: E402
RUN = REFERENCE if "--reference" in sys.argv else RESULTS   # which analysis outputs to draw
OUT = os.path.join(PAPER, "figures")
os.makedirs(OUT, exist_ok=True)

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy.ndimage import uniform_filter1d  # noqa: E402

# reference palette, categorical slots 1-3 (valid for all pairings), text inks
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, RULE, SHADE = "#191919", "#666666", "#d9d9d9", "#f2f2f2"
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral", "Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.linewidth": 0.6, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
    "legend.frameon": False, "savefig.dpi": 300, "pdf.fonttype": 42,
})

EPH = json.load(open(os.path.join(RUN, "ephemeris_final.json")))
T0_HJD, P_D = EPH["Tmax_hjd"], EPH["P_d"]          # 2459500.55775, 0.25449841 d
P_H = EPH["P_h"]
if not (abs(T0_HJD - 2459500.55775) < 1e-5 and abs(P_D - 0.25449841) < 1e-8):
    print(f"note: ephemeris differs from the paper (T0={T0_HJD:.5f}, P={P_D:.8f} d)")
TD = json.load(open(os.path.join(RUN, "timedomain.json")))
COEF, PHMAX_TD = np.array(TD["coef"]), TD["phmax"]


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"))
    plt.close(fig)
    print("saved", name)


def phase(t_mjd):
    """Rotation phase from g-band maximum (0 = maximum light), final ephemeris; t in HJD - 2400000.5."""
    return ((np.asarray(t_mjd) + 2400000.5 - T0_HJD) / P_D) % 1.0


def template(band, ph):
    """Two-harmonic ZTF light-curve model from timedomain.py (delta mag) at phase-from-maximum ph."""
    j = ["zg", "zr", "zi"].index(band)
    a1, b1, a2, b2 = COEF[4 * j:4 * j + 4]
    x = (np.asarray(ph) + PHMAX_TD) % 1.0
    return a1 * np.cos(2 * np.pi * x) + b1 * np.sin(2 * np.pi * x) + a2 * np.cos(4 * np.pi * x) + b2 * np.sin(4 * np.pi * x)


# ============================================================ Fig. 1: spectra
def fig_spectra():
    from fitlib import EXP, WG, chi2_single, interp_model, models_at, order_ids, sigs
    fit = json.load(open(os.path.join(RUN, "composite_fit.json")))
    tb, gb = fit["best"]["Teff"], fit["best"]["logg"]
    rv0 = {int(k): v for k, v in fit["RV"].items()}
    fbest = {int(k): v[0] for k, v in fit["main"]["per_exp"].items()}

    def norm_exp(e, cm):          # data / fitted calibration polynomial, and the composite model
        mods = models_at(e, tb, gb, 300, rv0[e])
        m = {k: fbest[e] * mods[k][0] + (1 - fbest[e]) * mods[k][1] for k in mods}
        _, mm = chi2_single(e, m, return_model=True)
        p = mm[cm] / m[cm]
        return EXP[e][cm]["w"], EXP[e][cm]["f"] / p, m[cm], EXP[e][cm]["iv"] * p ** 2

    mhe = interp_model(sigs[0], "HE", tb, gb, 300)          # smooth continuum from a line-masked DB model
    lm = np.ones_like(WG, bool)
    for lc in [3889, 3965, 4027, 4121, 4144, 4389, 4472, 4714, 4923, 5017, 5049, 5877, 6680, 7067,
               3971, 4102, 4342, 4863, 6565]:
        lm &= np.abs(WG - lc) > (60 if lc in (3971, 4102, 4342, 4863, 6565) else 25)
    sel = lm & (WG > 3800) & (WG < 7600)
    cpoly = np.polyfit(np.log(WG[sel]), np.log(mhe[sel]), 4)
    cont = lambda w: np.exp(np.polyval(cpoly, np.log(w)))  # noqa: E731

    windows = [("b1", 3850, 5100), ("r1", 6450, 6750)]
    offsets = {"H11": 0.0, "He11": -0.35}
    curves = {}
    for grp in ("H11", "He11"):
        es = [e for e in order_ids if EXP[e]["state"] == grp]
        for k, (cm, lo, hi) in enumerate(windows):
            wg = np.arange(lo, hi, 1.5)
            num = den = mod = 0
            for e in es:
                w, fl, m, iv = norm_exp(e, cm)
                fi = np.interp(wg, w, fl / cont(w))
                ii = np.interp(wg, w, iv * cont(w) ** 2)
                num, den, mod = num + fi * ii, den + ii, mod + np.interp(wg, w, m / cont(w))
            curves[(grp, k)] = (wg, uniform_filter1d(num / den, 2) + offsets[grp], mod / len(es) + offsets[grp], len(es))

    allmin = min(min(c[1].min(), c[2].min()) for c in curves.values())
    allmax = max(c[1].max() for (g, _), c in curves.items() if g == "H11")
    print(f"Fig 1: data/model range {allmin:.3f} .. {allmax:.3f}")
    ylo = np.floor((allmin - 0.03) * 50) / 50
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.85), gridspec_kw={"width_ratios": [2.5, 1], "wspace": 0.06},
                             sharey=True)
    for (grp, k), (wg, fl, mod, n) in curves.items():
        col = BLUE if grp == "H11" else ORANGE
        axes[k].plot(wg, fl, color=col, lw=0.8, zorder=2)
        axes[k].plot(wg, mod, color=INK, lw=0.9, zorder=3)
    lines = [[(3889.7, r"He I/H8"), (3965.8, r"He I/H$\epsilon$"), (4027, "He I"), (4102.9, r"H$\delta$"), (4341.7, r"H$\gamma$"), (4389, "He I"), (4472.7, "He I"),
              (4714, "He I"), (4862.7, r"H$\beta$"), (4923, "He I"), (5017, "He I")],
             [(6564.6, r"H$\alpha$"), (6680, "He I")]]
    label_y = allmax + 0.035
    for k, ls in enumerate(lines):
        for x, lab in ls:
            axes[k].axvline(x, color=RULE, lw=0.6, zorder=0)
            axes[k].text(x, label_y, lab, rotation=90, fontsize=6.5, color=INK2, ha="center", va="bottom")
        axes[k].set_xlim(*windows[k][1:])
        axes[k].set_xlabel("Vacuum wavelength (Å)")
    axes[1].set_xticks([6500, 6600, 6700])
    axes[0].set_ylim(ylo, label_y + 0.25)
    axes[0].set_ylabel("Normalised flux + offset")
    axes[1].tick_params(labelleft=False)
    handles = [Line2D([], [], color=BLUE, lw=1.2), Line2D([], [], color=ORANGE, lw=1.2), Line2D([], [], color=INK, lw=1.2)]
    states = fit["main"]["states"]
    labels = [f"2011-03-29, H-rich state ({curves[('H11', 0)][3]} exp., $f$ = {states['H11'][0]:.3f})",
              f"2011-03-30, He-rich state ({curves[('He11', 0)][3]} exp., $f$ = "
              f"{states['He11'][0]:.3f}), offset $-0.35$".replace("= -", "= −"),
              rf"Best composite model, $T_{{\rm eff}}$ = {tb:,.0f} K, log $g$ = {gb:.2f}"]
    fig.legend(handles, labels, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0), handlelength=1.6,
               columnspacing=1.4, fontsize=6.8)
    fig.subplots_adjust(left=0.065, right=0.99, bottom=0.15, top=0.885)
    save(fig, "fig1_spectra")
    return ylo, allmin


# ======================================================== Fig. 2: phase
def fig_phase():
    lc = np.load(os.path.join(RUN, "lc_arrays.npz"))
    x0 = 0.25                                                  # plotted phase range [0.25, 1.25): maximum at 1.0
    wrap = lambda p: np.where(p < x0, p + 1.0, p)              # noqa: E731

    # Gaia DR3 epoch photometry (VizieR I/355/epphot), frozen in data/photometry
    rows = []
    for line in open(os.path.join(ARCH, "gaia_epphot_vizier_full.tsv"), encoding="utf-8"):
        if not line.strip() or line.startswith("#"):
            continue
        try:
            rows.append([float(x) if x.strip() else np.nan for x in line.split("\t")[:4]])
        except ValueError:
            continue                                           # header, unit and separator lines
    g = np.array(rows)
    ok = np.isfinite(g[:, 3]) & np.isfinite(g[:, 0]) & (g[:, 1] > 0)
    tg = g[ok, 0] + 2455197.5 - 2400000.5
    gm = g[ok, 3]
    ge = np.maximum(1.0857 * g[ok, 2] / g[ok, 1], 0.005)
    big = ge > 5 * np.median(ge)
    print(f"Fig 2: Gaia epochs {ok.sum()}, median sigma {np.median(ge):.3f} mag; omitted (sigma > 5x median): "
          f"{[(round(float(s), 3), round(float(p), 3)) for s, p in zip(ge[big], phase(tg[big]))]}")

    fig, ax = plt.subplots(2, 1, figsize=(3.45, 4.3), sharex=True, gridspec_kw={"height_ratios": [1, 1.05], "hspace": 0.06})
    bins = np.linspace(x0, x0 + 1, 41)
    centres = 0.5 * (bins[1:] + bins[:-1])
    pp = np.linspace(x0, x0 + 1, 400)
    for band, col, mk, lab in [("zg", BLUE, "o", "ZTF $g$"), ("zr", ORANGE, "D", "ZTF $r$")]:
        m = lc["band"] == band
        p = wrap(phase(lc["t"][m]))
        idx = np.digitize(p, bins) - 1
        mb = np.array([np.mean(lc["y"][m][idx == k]) for k in range(40)])
        eb = np.array([np.std(lc["y"][m][idx == k]) / np.sqrt(max(1, np.sum(idx == k))) for k in range(40)])
        ax[0].plot(pp, template(band, pp), color=col, lw=1.0, alpha=0.9, zorder=2)
        ax[0].errorbar(centres, mb, yerr=eb, fmt=mk, ms=2.8, color=col, mec="white", mew=0.4, lw=0.6, label=lab + " (binned)", zorder=3)
    ax[0].errorbar(wrap(phase(tg[~big])), gm[~big] - np.median(gm), yerr=ge[~big], fmt="s", ms=2.8, color=AQUA,
                   mfc="white", mew=0.7, lw=0.5, label="Gaia DR3 $G$ epochs", zorder=1)
    ax[0].invert_yaxis()
    ax[0].set_ylabel(r"$\Delta$mag")
    ax[0].legend(loc="lower center", ncol=3, fontsize=6.3, handletextpad=0.3, columnspacing=0.9, borderaxespad=0.3)
    yl = ax[0].get_ylim()
    ax[0].set_ylim(yl[0] + 0.06, yl[1])                        # room for the legend below the curve (axis inverted)

    sd = EPH["sdss"]
    ph = np.array([s["ph_final"] for s in sd])
    eph = np.array([s["eph_final"] for s in sd])
    fv = np.array([s["f"] for s in sd])
    ef = np.array([s["ef"] for s in sd])
    st = [s["state"] for s in sd]
    lo_cov, hi_cov = wrap(ph).min(), wrap(ph).max()
    for a in ax:
        a.axvspan(x0, lo_cov - 0.02, color=SHADE, zorder=0, lw=0)
        a.axvspan(hi_cov + 0.02, x0 + 1, color=SHADE, zorder=0, lw=0)
    for sname, col, mk, lab in [("He06", AQUA, "s", "SDSS 2006-05-23"), ("H11", BLUE, "o", "SDSS 2011-03-29"),
                                ("He11", ORANGE, "D", "SDSS 2011-03-30")]:
        m = np.array([s == sname for s in st])
        ax[1].errorbar(wrap(ph[m]), fv[m], xerr=eph[m], yerr=ef[m], fmt=mk, ms=4.5, color=col, mec="white", mew=0.8,
                       lw=0.8, label=lab, zorder=3)
    ax[1].axhline(0, color=INK2, lw=0.6, zorder=1)
    ax[1].set_ylim(-0.12, 0.72)
    ax[1].set_ylabel(r"Visible H fraction $f$")
    ax[1].set_xlabel("Rotation phase (0 and 1 = $g$-band maximum)")
    ax[1].set_xlim(x0, x0 + 1)
    ax[1].legend(loc="upper left", fontsize=6.3, handletextpad=0.3, borderaxespad=0.4)
    ax[1].text(1.10, 0.36, "no spectra", ha="center", va="center", fontsize=6.3, color=INK2, rotation=90)
    ax[1].text(0.405, 0.36, "no spectra", ha="center", va="center", fontsize=6.3, color=INK2, rotation=90)
    fig.suptitle(f"J1528+2138 folded on $P$ = {P_H:.6f} h (final ephemeris)", fontsize=7.6, y=0.985)
    fig.subplots_adjust(left=0.165, right=0.97, top=0.94, bottom=0.095)
    save(fig, "fig2_phase")
    return [(s["expo"], s["state"], round(s["ph_final"], 3), round(s["eph_final"], 3), round(s["f"], 3), round(s["ef"], 3)) for s in sd]


# ======================================================= Fig. 3: line EWs
def fig_lines():
    ew = json.load(open(os.path.join(RUN, "line_ews.json")))
    names = ["HeI4026", "HeI4388", "HeI4471", "HeI4713", "HeI4922", "HeI5016", "HeI5876", "HeI6678", "HeI7065",
             "Hd", "Hg", "Hb", "Ha"]
    nice = {"Hd": r"H$\delta$", "Hg": r"H$\gamma$", "Hb": r"H$\beta$", "Ha": r"H$\alpha$"}
    dd, de = [], []
    for n in names:
        cam = "r1" if n in ("HeI6678", "HeI7065", "Ha") else "b1"

        def wmean(states):
            rows = [r for r in ew if r["line"] == n and r["cam"] == cam and r["state"] in states]
            v = np.array([r["EW"] for r in rows])
            e = np.array([r["eEW"] for r in rows])
            return np.sum(v / e ** 2) / np.sum(1 / e ** 2), 1 / np.sqrt(np.sum(1 / e ** 2))

        a, ea = wmean(["H11"])
        b, eb = wmean(["He06", "He11"])
        dd.append(a - b)
        de.append(np.hypot(ea, eb))
    dd, de = np.array(dd), np.array(de)
    for n, v, e in zip(names, dd, de):
        print(f"Fig 3: {n:8s} {v:+6.2f} +/- {e:4.2f}  {v / e:+5.1f} sigma")
    fig, ax = plt.subplots(figsize=(3.45, 3.0))
    yy = np.arange(len(names))[::-1]
    for i, (n, v, e) in enumerate(zip(names, dd, de)):
        col, mk = (ORANGE, "D") if n.startswith("HeI") else (BLUE, "o")
        ax.errorbar(v, yy[i], xerr=e, fmt=mk, ms=4.5, color=col, mec="white", mew=0.8, lw=0.9, zorder=3)
        pad = 0.45
        ax.text(v + e + pad if v >= 0 else v - e - pad, yy[i], f"{v / e:+.1f}".replace("-", "−") + "$\\sigma$",
                va="center", ha="left" if v >= 0 else "right", fontsize=6.5, color=INK)
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    ax.axhline(3.5, color=RULE, lw=0.6, zorder=0)
    ax.set_yticks(yy)
    ax.set_yticklabels([nice.get(n, n.replace("HeI", "He I ")) for n in names])
    ax.tick_params(axis="y", which="minor", left=False, right=False)
    lo = min(dd - de) - 3.0                                   # room for the labels outside the error bars
    hi = max(dd + de) + 3.4
    ax.set_xlim(lo, hi)
    ax.set_xlabel(r"EW(H-rich state) $-$ EW(He-rich states)  (Å)")
    fig.subplots_adjust(left=0.17, right=0.97, top=0.97, bottom=0.14)
    save(fig, "fig3_lines")
    return list(zip(names, np.round(dd, 2), np.round(de, 2), np.round(dd / de, 1)))


if __name__ == "__main__":
    fig_spectra()
    table = fig_phase()
    print("Table 1 data (expo, state, phase, sigma_phase, f, sigma_f):")
    for row in table:
        print("  ", row)
    fig_lines()
