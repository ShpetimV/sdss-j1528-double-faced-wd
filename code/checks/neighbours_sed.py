import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import requests, io, os, json, numpy as np, polars as pl, sys
H={'User-Agent':'j1528-repro/1.0 (research reproduction)'}; A=ARCH
RA,DEC=232.03418,21.646378
# PS1 DR2 stack/mean objects within 8"
for tab in ['mean','stack']:
    try:
        cols='[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag]' if tab=='mean' else '[objID,raMean,decMean,primaryDetection,gPSFMag,rPSFMag,iPSFMag,zPSFMag,yPSFMag,iKronMag]'
        r=requests.get(f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/{tab}.csv",params={'ra':RA,'dec':DEC,'radius':8/3600,'columns':cols},headers=H,timeout=180)
        d=pl.read_csv(io.StringIO(r.text)); d=d.with_columns((((pl.col('raMean')-RA)*np.cos(np.radians(DEC))*3600)**2+((pl.col('decMean')-DEC)*3600)**2).sqrt().alias('sep'),((pl.col('decMean')-DEC)*3600).alias('dN'),((pl.col('raMean')-RA)*np.cos(np.radians(DEC))*3600).alias('dE')).sort('sep')
        print(f"PS1 DR2 {tab} within 8\": {d.height} rows"); print(d.select([c for c in d.columns if c not in ('raMean','decMean')]).head(12))
    except Exception as e: print('ps1',tab,'err',str(e)[:200])
# SDSS DR16 photometric objects within 8" (VizieR CfA)
try:
    r=requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",params={'-source':'V/154/sdss16','-c':f'{RA} {DEC}','-c.rs':'8','-out':'_r,RA_ICRS,DE_ICRS,class,umag,gmag,rmag,imag,zmag','-out.max':'20'},headers=H,timeout=120)
    print("SDSS DR16 within 8\":"); print("\n".join([l for l in r.text.splitlines() if l and not l.startswith('#')][:15]))
except Exception as e: print('sdss err',e)
# SED: observed photometry vs model (AB), predicted W1
from fitlib import interp_model, WG, sigs
obs={'FUV':(1528,17.53,0.05),'NUV':(2271,17.78,0.03),'u':(3551,18.234,0.02),'g':(4810,18.423,0.01),'r':(6170,18.756,0.01),'i':(7520,19.151,0.02),'z':(8670,19.365,0.03),'y':(9620,19.543,0.06)}
# synthetic AB at effective wavelengths (narrow windows) from unconvolved-ish model; extend to W1 using model grid (goes to 3e5 A)
import glob
from fitlib import grids
def model_full(kind,T,lg,y=None):
    # nearest grid in logg, linear in T on raw grid (native wavelengths re-gridded to WG only covers <9600; use raw files instead)
    return None
BASE=WORK
def parse(p):
    with open(p,'r',errors='replace') as f: lines=f.read().splitlines()
    N=int(lines[0].split()[0]); i=1; wl=[]
    while len(wl)<N: wl+= [float(x) for x in lines[i].split()]; i+=1
    wl=np.array(wl); T=[]; FL=[]
    while i<len(lines):
        hdr=lines[i]; i+=1
        if 'temperature' not in hdr: continue
        fl=[]
        while len(fl)<N and i<len(lines): fl+= [float(x.replace('D','E')) for x in lines[i].split()]; i+=1
        T.append(float(hdr.split('=')[1].split()[0])); FL.append(fl)
    return wl,np.array(T),np.array(FL)
wl,T,FL=parse(os.path.join(BASE,'models_x','he1d','models','800_300_ML125'))
for Te in [27000,30000,33000]:
    j=np.argmin(abs(T-Te)); Fnu=FL[j]   # H_nu
    def abmag(lam,width=0.1):
        m=(wl>lam*(1-width))&(wl<lam*(1+width)); return -2.5*np.log10(np.mean(Fnu[m]))
    # scale to g
    off=obs['g'][1]-abmag(4810)
    pred={k:abmag(v[0])+off for k,v in obs.items()}; pred['W1']=abmag(33526)+off; pred['W2']=abmag(46028)+off
    print(f"DB model Teff={T[j]:.0f}: "+" ".join(f"{k}:{obs[k][1]-pred[k]:+.2f}" for k in obs)+f" | predicted W1(AB)={pred['W1']:.2f} (Vega {pred['W1']-2.699:.2f}), W2(AB)={pred['W2']:.2f}")
print("unWISE/CatWISE W1 flux 52.6+-6.0 Vega-nMgy -> W1 = %.2f Vega = %.2f AB, centroid 1.9\" N of the WD"%(22.5-2.5*np.log10(52.57),22.5-2.5*np.log10(52.57)+2.699))
