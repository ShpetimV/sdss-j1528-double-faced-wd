from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
"""Shared fitting machinery for the J1528+2138 composite-atmosphere analysis.
Loads fresh per-exposure SDSS spectra (work/exposures.npz) and Tremblay public model grids
(model_grids_lnl.npz: <3D> pure-H DA and 1D He-rich LTE, H_nu converted to F_lambda),
convolves models to the per-camera SDSS resolution (wdisp) and provides chi2 machinery with a
Legendre multiplicative calibration polynomial per camera solved linearly.
"""
import numpy as np, os, json
from numpy.polynomial import legendre as Lg
from scipy.ndimage import median_filter
BASE = WORK
c = 299792.458
G = np.load(os.path.join(BASE, 'model_grids_lnl.npz')); WG = G['WG']
keys = [tuple(k) for k in json.loads(str(G['keys']))]
grids = {k: (G[f"T{i}"], G[f"F{i}"].astype(float)) for i, k in enumerate(keys)}
E = np.load(os.path.join(BASE, 'exposures.npz')); meta = json.loads(str(E['meta']))
BAD = [(5572, 5583), (5888, 5900), (6295, 6305), (6360, 6368), (6865, 6960), (7160, 7330)]

def rng(m):
    leg = m['file'].startswith('spec-2161')
    return ((3830, 6100) if leg else (3800, 6250)) if m['cam'] == 'b1' else (5950, 7550)

EXP = {}
for i, m in enumerate(meta):
    w = E[f'w{i}']; f = E[f'f{i}']; iv = E[f'iv{i}']; wd = E[f'wdisp{i}']; sky = E[f'sky{i}']
    lo, hi = rng(m); sel = (w > lo) & (w < hi) & (iv > 0)
    for a, b in BAD: sel &= ~((w > a) & (w < b))
    mf = median_filter(f, 25); r = (f - mf) * np.sqrt(iv); sel &= np.abs(r) < 6
    sig_ln = np.median(wd[sel]) * 1e-4 * np.log(10)
    x = (w[sel] - lo) / (hi - lo) * 2 - 1
    EXP.setdefault(m['expo'], {'state': m['state'], 'hjd': m['hjd'], 'mjd': m['mjd_mid']})[m['cam']] = dict(
        w=w[sel], f=f[sel], iv=iv[sel], x=x, sig=sig_ln, sky=sky[sel])
order_ids = sorted(EXP, key=lambda k: EXP[k]['hjd'])
dln = np.log(WG[1] / WG[0])

def conv(F, sig):
    n = int(np.ceil(4 * sig / dln)); k = np.exp(-0.5 * (np.arange(-n, n + 1) * dln / sig) ** 2); k /= k.sum()
    return np.apply_along_axis(lambda r: np.convolve(r, k, mode='same'), -1, F)

sigs = sorted(set(round(EXP[e][cm]['sig'], 6) for e in EXP for cm in ['b1', 'r1']))
CONV = {}
for s in sigs:
    for k, (T, F) in grids.items(): CONV[(s,) + k] = np.log(conv(F, s))

def interp_model(s, kind, teff, logg, y=None):
    lgs = np.array(sorted(set(k[1] for k in grids if k[0] == kind)))
    j = np.clip(np.searchsorted(lgs, logg) - 1, 0, len(lgs) - 2); g0, g1 = lgs[j], lgs[j + 1]; tg = (logg - g0) / (g1 - g0)
    out = 0
    for gg, wg in [(g0, 1 - tg), (g1, tg)]:
        T, _ = grids[(kind, gg, y)]; L = CONV[(s, kind, gg, y)]
        i = np.clip(np.searchsorted(T, teff) - 1, 0, len(T) - 2); tt = (teff - T[i]) / (T[i + 1] - T[i])
        out = out + wg * ((1 - tt) * L[i] + tt * L[i + 1])
    return np.exp(out)

YCODE = {-2.0: 20, -5.0: 50, -8.0: 80}
def interp_he_logy(s, teff, logg, logy):
    """He-rich model with log(H/He) interpolated linearly (in log flux) between -8, -5, -2 grids."""
    pts = [-8.0, -5.0, -2.0]; logy = float(np.clip(logy, -8, -2))
    j = 0 if logy <= -5 else 1; a, b = pts[j], pts[j + 1]; t = (logy - a) / (b - a)
    return np.exp((1 - t) * np.log(interp_model(s, 'HE', teff, logg, YCODE[a])) + t * np.log(interp_model(s, 'HE', teff, logg, YCODE[b])))

def models_at(e, teff, logg, yHe, v, zeeman_B=0.0):
    out = {}
    for cm in ['b1', 'r1']:
        d = EXP[e][cm]; s = round(d['sig'], 6); wr = d['w'] / (1 + v / c)
        mh = interp_model(s, 'DA', teff, logg, None)
        if zeeman_B > 0: mh = zeeman_broaden(mh, zeeman_B)
        MH = np.interp(wr, WG, mh); MHe = np.interp(wr, WG, interp_model(s, 'HE', teff, logg, yHe))
        out[cm] = (MH, MHe)
    return out

def zeeman_broaden(spec, B_MG):
    """Linear Zeeman triplet: pi (0.5) + sigma+- (0.25 each) shifted by +-4.67e-13 lam^2 B. Applied in ln-lambda:
    dlnlam = 4.67e-13*lam*B -> wavelength-dependent; approximate per 200-A chunk."""
    out = spec.copy(); B = B_MG * 1e6
    lam = WG
    shift_ln = 4.67e-13 * lam * B  # d(ln lam)
    npix_shift = shift_ln / dln
    idx = np.arange(len(spec))
    up = np.interp(idx - npix_shift, idx, spec); dn = np.interp(idx + npix_shift, idx, spec)
    return 0.5 * spec + 0.25 * up + 0.25 * dn

FGRID = np.linspace(-0.3, 1.3, 161)

def chi2_f(e, mods, order=5, fgrid=FGRID, cams=('b1', 'r1'), pixmask=None):
    tot = np.zeros(len(fgrid))
    for cm in cams:
        d = EXP[e][cm]; MH, MHe = mods[cm]; w = d['iv'].copy(); y = d['f']
        if pixmask is not None: w = w * pixmask(d['w'])
        B = Lg.legvander(d['x'], order); D = MH - MHe
        G0 = (B * (w * MHe * MHe)[:, None]).T @ B; G1 = (B * (w * MHe * D)[:, None]).T @ B; G2 = (B * (w * D * D)[:, None]).T @ B
        h0 = B.T @ (w * y * MHe); h1 = B.T @ (w * y * D); yy = np.sum(w * y * y)
        Gf = G0[None] + 2 * fgrid[:, None, None] * G1[None] + (fgrid ** 2)[:, None, None] * G2[None]
        hf = h0[None] + fgrid[:, None] * h1[None]
        cf = np.linalg.solve(Gf, hf[..., None])[..., 0]; tot += yy - np.einsum('ij,ij->i', hf, cf)
    return tot

def chi2_single(e, Mdict, order=5, cams=('b1', 'r1'), pixmask=None, return_model=False):
    tot = 0; mods = {}
    for cm in cams:
        d = EXP[e][cm]; M = Mdict[cm]; w = d['iv'].copy(); y = d['f']
        if pixmask is not None: w = w * pixmask(d['w'])
        B = Lg.legvander(d['x'], order); A = B * M[:, None]
        Gm = (A * w[:, None]).T @ A; h = A.T @ (w * y); cf = np.linalg.solve(Gm, h)
        mod = A @ cf; tot += np.sum(w * (y - mod) ** 2); mods[cm] = mod
    return (tot, mods) if return_model else tot

def npix(e, cams=('b1', 'r1')): return sum(len(EXP[e][cm]['w']) for cm in cams)
