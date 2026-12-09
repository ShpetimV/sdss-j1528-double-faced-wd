from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import numpy as np, polars as pl, io, os, json
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u
from astropy.timeseries import LombScargle
A=ARCH; RUN=RESULTS
rng=np.random.default_rng(42); c=SkyCoord(232.03418*u.deg,21.646378*u.deg)
def pmin(xs,ys):
    x0=xs.mean(); sc=(xs.max()-xs.min())/2; X=(xs-x0)/sc; p=np.polyfit(X,ys,2)
    xb=-p[1]/(2*p[0]); return x0+xb*sc, p[0]/sc**2, np.polyval(p,xb)   # min location, curvature coefficient a (chi2 = a dx^2 + ...), min value
Z=pl.read_csv(os.path.join(A,'ztf_lc_latest.csv'),infer_schema_length=10000).filter((pl.col('catflags')==0)&(pl.col('magerr')<0.2))
Z=Z.with_columns((pl.col('mag')-pl.col('mag').median().over('oid')).alias('dm'))
t=Z['hjd'].to_numpy()-2400000.5; y=Z['dm'].to_numpy(); e=Z['magerr'].to_numpy(); band=Z['filtercode'].to_numpy(); oid=Z['oid'].to_numpy()
T0=59500.0; NH=2; uo=np.unique(oid); bands=['zg','zr','zi']
def design(f,tt,bb,oo,nh=NH):
    cols=[(oo==o).astype(float) for o in uo]
    for b in bands:
        for k in range(1,nh+1):
            ph=2*np.pi*k*f*(tt-T0); cols+= [np.cos(ph)*(bb==b), np.sin(ph)*(bb==b)]
    return np.vstack(cols).T
def chi2_at(f,tt=t,yy=y,ee=e,bb=band,oo=oid,nh=NH,ret=False):
    X=design(f,tt,bb,oo,nh)/ee[:,None]; coef=np.linalg.lstsq(X,yy/ee,rcond=None)[0]; r=yy/ee-X@coef
    return (np.sum(r**2),coef) if ret else np.sum(r**2)
fg=np.arange(3.9292939-0.0004,3.9292939+0.0004,1e-6); ch=np.array([chi2_at(f) for f in fg]); f0=fg[np.argmin(ch)]
fine=np.linspace(f0-3e-6,f0+3e-6,31); chf=np.array([chi2_at(f) for f in fine]); fb,a,_=pmin(fine,chf)
chimin,coef=chi2_at(fb,ret=True); dof=len(y)-len(coef)-1; s2=chimin/dof; ef_curv=np.sqrt(s2/a)
print(f"ZTF N={len(y)} (g {np.sum(band=='zg')}, r {np.sum(band=='zr')}, i {np.sum(band=='zi')}), MJD {t.min():.0f}-{t.max():.0f}; f={fb:.7f} +- {ef_curv:.7f} c/d (curv., red.chi2={s2:.2f}); P={24/fb:.6f} h")
bs=[]
for i in range(100):
    idx=rng.integers(0,len(y),len(y)); ff=np.linspace(fb-6e-6,fb+6e-6,13)
    cc=np.array([chi2_at(f,t[idx],y[idx],e[idx],band[idx],oid[idx]) for f in ff]); bs.append(pmin(ff,cc)[0])
ef=float(np.std(bs)); print(f"  bootstrap f err = {ef:.7f} c/d  -> P err = {24/fb**2*ef*3600:.3f} s")
for lab,fa in [('f+1/yr',fb+1/365.25),('f-1/yr',fb-1/365.25),('f+1/sid.d',fb+1.0027),('f-1/sid.d',fb-1.0027),('f/2 (2-harm)',fb/2)]:
    fz=np.linspace(fa-2e-5,fa+2e-5,41); cz=min(chi2_at(x) for x in fz); print(f"  alias {lab}: f={fa:.5f}  dchi2={cz-chimin:.1f}")
nO=len(uo); amps={}
for j,b in enumerate(bands):
    a1,b1,a2,b2=coef[nO+4*j:nO+4*j+4]; amps[b]=(float(np.hypot(a1,b1)),float(np.hypot(a2,b2)),float(np.arctan2(b1,a1)))
    print(f"  band {b}: harm1 semi-amp={amps[b][0]:.4f} mag, harm2={amps[b][1]:.4f}, phase1={amps[b][2]:.3f} rad")
print(f"  r/g amp ratio={amps['zr'][0]/amps['zg'][0]:.3f}, i/g={amps['zi'][0]/amps['zg'][0]:.3f}; phase diff r-g={amps['zr'][2]-amps['zg'][2]:+.3f} rad, i-g={amps['zi'][2]-amps['zg'][2]:+.3f} rad")
phgrid=np.linspace(0,1,1001)
def tmpl(b,ph):
    j=bands.index(b); a1,b1,a2,b2=coef[nO+4*j:nO+4*j+4]; return a1*np.cos(2*np.pi*ph)+b1*np.sin(2*np.pi*ph)+a2*np.cos(4*np.pi*ph)+b2*np.sin(4*np.pi*ph)
phmax=phgrid[np.argmin(tmpl('zg',phgrid))]; Tmax=T0+phmax/fb
duty=float(np.mean(tmpl('zg',phgrid)< -0.5*amps['zg'][0])); fbright=float(np.mean(tmpl('zg',phgrid)<0))
print(f"  epoch of g maximum: HJD {Tmax+2400000.5:.5f}; frac brighter than mean={fbright:.2f}; brighter than -0.5 semi-amp={duty:.2f}; g peak-to-peak={tmpl('zg',phgrid).max()-tmpl('zg',phgrid).min():.3f}")
r=y-design(fb,t,band,oid)@coef
for b in ['zg','zr']:
    m=band==b; ls=LombScargle(t[m],r[m],e[m]); fr,pw=ls.autopower(minimum_frequency=0.05,maximum_frequency=48,samples_per_peak=10)
    k=np.argmax(pw); print(f"  residual LS {b}: max power {pw[k]:.4f} at f={fr[k]:.5f} c/d (P={24/fr[k]:.3f} h), FAP={ls.false_alarm_probability(pw[k]):.2e}")
seas=np.floor((t-58200)/365.25).astype(int); oc=[]
for s in np.unique(seas):
    m=seas==s
    if m.sum()<60: continue
    grid=np.linspace(-0.12,0.12,121); res=[]
    for dph in grid:
        X=np.vstack([(oid[m]==o).astype(float) for o in uo if np.any(oid[m]==o)]+[np.array([tmpl(b,ph) for b,ph in zip(band[m],(fb*(t[m]-T0)-dph)%1)])]).T
        cc=np.linalg.lstsq(X/e[m][:,None],y[m]/e[m],rcond=None)[0]; res.append(np.sum((y[m]/e[m]-(X/e[m][:,None])@cc)**2))
    res=np.array(res); k=np.argmin(res); s2s=max(1,res[k]/(m.sum()-5)); within=grid[(res-res[k])/s2s<1]
    oc.append((float(np.mean(t[m])),float(grid[k]),float((within.max()-within.min())/2+0.001),int(m.sum())))
oc=np.array(oc); print("  season O-C (MJD, cycles, err, N):",[(int(a),round(b,3),round(c_,3),int(n)) for a,b,c_,n in oc])
W=1/oc[:,2]**2; Xq=np.vstack([np.ones(len(oc)),oc[:,0]-T0,(oc[:,0]-T0)**2]).T; covq=np.linalg.inv((Xq*W[:,None]).T@Xq); sq=covq@(Xq*W[:,None]).T@oc[:,1]
print(f"  O-C quadratic term = {sq[2]:.2e} +- {np.sqrt(covq[2,2]):.2e} cyc/d^2 -> Pdot = {-2*sq[2]/fb**2:.2e} +- {2*np.sqrt(covq[2,2])/fb**2:.2e} d/d")
# Gaia
txt=open(os.path.join(A,'gaia_epphot_vizier.tsv')).read().splitlines(); hdr=None; rows=[]
for L in txt:
    if not L or L.startswith('#'): continue
    if hdr is None: hdr=[h.strip() for h in L.split('\t')]; continue
    parts=L.split('\t')
    if len(parts)==len(hdr):
        try: float(parts[0]); rows.append([x.strip() for x in parts])
        except: pass
G={h:np.array([float(r_[i]) if r_[i] not in ('',) else np.nan for r_ in rows]) for i,h in enumerate(hdr) if h in ('TimeG','FG','e_FG','Gmag','TimeBP','BPmag','TimeRP','RPmag','FBP','FRP','e_FBP','e_FRP')}
print("  Gaia columns found:",list(G.keys()),'rows',len(rows))
okg=np.isfinite(G['Gmag'])&np.isfinite(G['TimeG'])&(G['FG']>0)
tgg=G['TimeG'][okg]+2455197.5-2400000.5; gm=G['Gmag'][okg]; ge=np.maximum(1.0857*G['e_FG'][okg]/G['FG'][okg],0.005)
print(f"  Gaia G epochs: {okg.sum()} (MJD {tgg.min():.0f}-{tgg.max():.0f})")
P=pl.read_csv(os.path.join(A,'ps1_dr2_detections.csv')).filter((pl.col('psfFlux')>0)&(pl.col('psfQfPerfect')>0.85))
hale=EarthLocation(lat=20.7083*u.deg,lon=-156.2571*u.deg,height=3055*u.m)
tpT=Time(P['obsTime'].to_numpy(),format='mjd',scale='tai'); tp=(tpT.utc+tpT.light_travel_time(c,kind='heliocentric',location=hale)).mjd
pm=-2.5*np.log10(P['psfFlux'].to_numpy()/3631); pe=np.maximum(1.0857*P['psfFluxErr'].to_numpy()/P['psfFlux'].to_numpy(),0.01); pf=P['filterID'].to_numpy()
print(f"  PS1 detections: {len(pm)} (MJD {tp.min():.0f}-{tp.max():.0f}); per filter {np.unique(pf,return_counts=True)}")
def phase_fit(tt,mm,ee,groups,tb='zg'):
    grid=np.linspace(-0.5,0.5,401); out=[]
    for d in grid:
        T=tmpl(tb,(fb*(tt-T0)-d)%1)
        X=np.vstack([(groups==g).astype(float) for g in np.unique(groups)]+[T]).T
        cc=np.linalg.lstsq(X/ee[:,None],mm/ee,rcond=None)[0]; out.append((np.sum((mm/ee-(X/ee[:,None])@cc)**2),cc[-1]))
    chs=np.array([o[0] for o in out]); k=np.argmin(chs); s2=max(1,chs[k]/(len(mm)-len(np.unique(groups))-2))
    within=grid[(chs-chs[k])/s2<1]
    # no-signal chi2
    X0=np.vstack([(groups==g).astype(float) for g in np.unique(groups)]).T; c0=np.linalg.lstsq(X0/ee[:,None],mm/ee,rcond=None)[0]; chi0=np.sum((mm/ee-(X0/ee[:,None])@c0)**2)
    return float(grid[k]),float((within.max()-within.min())/2+0.0025),float(out[k][1]),float((chi0-chs[k])/s2),float(s2)
gd,gerr,ga,gsig,gs2=phase_fit(tgg,gm,ge,np.zeros(len(gm)))
print(f"  Gaia G: phase offset vs ZTF ephemeris = {gd:+.3f} +- {gerr:.3f} cyc, amp scale vs ZTF g = {ga:.2f}, dchi2(signal vs const)={gsig:.1f} (red.chi2 {gs2:.1f}); mean MJD {tgg.mean():.0f}")
pdd,perr,pa,psig,ps2=phase_fit(tp,pm,pe,pf)
print(f"  PS1 all bands: phase offset = {pdd:+.3f} +- {perr:.3f} cyc, amp scale = {pa:.2f}, dchi2(signal)={psig:.1f} (red.chi2 {ps2:.1f}); mean MJD {tp.mean():.0f}")
pts=np.array([[t.mean(),0.0,0.004],[tgg.mean(),gd,gerr],[tp.mean(),pdd,perr]])
W=1/pts[:,2]**2; X=np.vstack([np.ones(3),pts[:,0]-T0]).T; cov=np.linalg.inv((X*W[:,None]).T@X); sol=cov@(X*W[:,None]).T@pts[:,1]
dfc=float(sol[1]); edfc=float(np.sqrt(cov[1,1])); print(f"  O-C slope incl. Gaia+PS1 = {dfc:.2e} +- {edfc:.2e} c/d  -> refined f = {fb+dfc:.7f} +- {edfc:.7f}")
EXm=json.loads(str(np.load(os.path.join(WORK, 'exposures.npz'))['meta']))
FIT=json.load(open(os.path.join(RUN,'composite_fit.json'))); fvals={int(k):v for k,v in FIT['main']['per_exp'].items()}
seen=set(); rows_=[]
for m in EXm:
    if m['expo'] in seen: continue
    seen.add(m['expo']); tt=m['hjd']-2400000.5
    ph=((fb*(tt-T0))-phmax)%1; sph=ef*abs(tt-T0); ph2=(((fb+dfc)*(tt-T0))-phmax)%1; sph2=np.hypot(edfc*abs(tt-T0),0.004)
    rows_.append(dict(expo=m['expo'],state=m['state'],hjd=m['hjd'],ph=float(ph),eph=float(sph),ph_ref=float(ph2),eph_ref=float(sph2),f=fvals[m['expo']][0],ef=fvals[m['expo']][1],dm=float(tmpl('zg',np.array([(ph+phmax)%1]))[0])))
for q in rows_: print(f"  SDSS {q['expo']} {q['state']}: phase(ZTF-only)={q['ph']:.3f}+-{q['eph']:.3f}  phase(refined)={q['ph_ref']:.3f}+-{q['eph_ref']:.3f}  pred dm_g={q['dm']:+.3f}  f_H={q['f']:.2f}+-{q['ef']:.2f}")
json.dump(dict(f=fb,f_err_boot=ef,f_err_curv=ef_curv,P_h=24/fb,T0=T0,phmax=phmax,Tmax_hjd=Tmax+2400000.5,amps=amps,gaia=dict(offset=gd,err=gerr,amp=ga,dchi2=gsig,mjd=float(tgg.mean()),n=int(okg.sum())),
               ps1=dict(offset=pdd,err=perr,amp=pa,dchi2=psig,mjd=float(tp.mean()),n=len(pm)),oc_seasons=oc.tolist(),pdot=[float(-2*sq[2]/fb**2),float(2*np.sqrt(covq[2,2])/fb**2)],df_corr=dfc,df_corr_err=edfc,sdss=rows_,duty_half=duty,frac_bright=fbright,coef=coef[nO:].tolist()),
          open(os.path.join(RUN,'timedomain.json'),'w'),indent=1,default=float)
np.savez(os.path.join(RUN,'lc_arrays.npz'),t=t,y=y,e=e,band=band.astype(str),tg=tgg,gm=gm,ge=ge,tp=tp,pm=pm,pe=pe,pf=pf)
