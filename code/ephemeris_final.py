from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import numpy as np, json, os
from astropy.time import Time
RUN=RESULTS; A=ARCH
TD=json.load(open(os.path.join(RUN,'timedomain.json'))); L=np.load(os.path.join(RUN,'lc_arrays.npz'))
f0=TD['f']; sf0=TD['f_err_boot']; T0=TD['T0']; phmax=TD['phmax']; coef=np.array(TD['coef'])
def tmpl(ph):
    a1,b1,a2,b2=coef[0:4]; return a1*np.cos(2*np.pi*ph)+b1*np.sin(2*np.pi*ph)+a2*np.cos(4*np.pi*ph)+b2*np.sin(4*np.pi*ph)
rows=[];hdr=None
for Ln in open(os.path.join(A,'gaia_epphot_vizier_full.tsv')).read().splitlines():
    if not Ln or Ln.startswith('#'): continue
    if hdr is None: hdr=[h.strip() for h in Ln.split('\t')]; continue
    p=Ln.split('\t')
    try: rows.append([float(x) if x.strip() else np.nan for x in p])
    except: pass
G={h:np.array([r[i] for r in rows]) for i,h in enumerate(hdr)}
ok=np.isfinite(G['Gmag'])&np.isfinite(G['TimeG'])&(G['FG']>0)
tg=G['TimeG'][ok]+2455197.5-2400000.5-69.2/86400; gm=G['Gmag'][ok]; ge=np.maximum(1.0857*G['e_FG'][ok]/G['FG'][ok],0.005)   # TCB->~UTC offset
def offs(tt,mm,ee,groups):
    grid=np.linspace(-0.3,0.3,1201); chs=[]
    for d in grid:
        T=tmpl((f0*(tt-T0)-d)%1); X=np.vstack([(groups==g).astype(float) for g in np.unique(groups)]+[T]).T
        cc=np.linalg.lstsq(X/ee[:,None],mm/ee,rcond=None)[0]; chs.append(np.sum((mm/ee-(X/ee[:,None])@cc)**2))
    chs=np.array(chs); k=np.argmin(chs); s2=max(1,chs[k]/(len(mm)-len(np.unique(groups))-2)); w=grid[(chs-chs[k])/s2<1]
    return grid[k],(w.max()-w.min())/2+0.0025
gd,gerr=offs(tg,gm,ge,np.zeros(len(gm))); gerr=np.hypot(gerr,0.005)
pdd,perr=offs(L['tp'],L['pm'],L['pe'],L['pf'])
tz=L['t'].mean(); sz=np.hypot(sf0*abs(tz-T0),0.003)
pts=np.array([[tz,0.0,sz],[tg.mean(),gd,gerr],[L['tp'].mean(),pdd,perr]])
print("O-C vs ZTF-only ephemeris (MJD, cycles, err): ",np.round(pts,4).tolist(), " Gaia n=",ok.sum())
W=1/pts[:,2]**2; X=np.vstack([np.ones(3),pts[:,0]-T0]).T
Am=np.vstack([X*np.sqrt(W)[:,None],[0,1/sf0]]); b=np.r_[pts[:,1]*np.sqrt(W),0]
cov=np.linalg.inv(Am.T@Am); sol=cov@Am.T@b; chi2=np.sum((Am@sol-b)**2)
f_fin=f0-sol[1]; sf_fin=np.sqrt(cov[1,1]); P_h=24/f_fin; sP_s=86400/f_fin**2*sf_fin
Tmax=T0+(phmax+sol[0])/f0; sT=np.sqrt(cov[0,0])/f_fin*86400
print(f"FINAL ephemeris: HJD(g max) = {Tmax+2400000.5:.5f} +- {sT/86400:.5f} d ; f = {f_fin:.7f} +- {sf_fin:.7f} c/d ; P = {P_h:.6f} h = {1/f_fin:.8f} d +- {sP_s:.3f} s ; chi2={chi2:.2f} (dof 2)")
for date in ['2027-03-15','2027-05-15','2027-07-15']:
    t=Time(date).mjd; sph=np.sqrt((sT/86400*f_fin)**2+(sf_fin*(t-Tmax))**2); print(f"  {date}: phase error = {sph:.4f} cycles = {sph/f_fin*1440:.1f} min")
t=Time('2027-05-15T00:00:00').mjd; E=np.ceil((t-Tmax)*f_fin); print("  g maxima after 2027-05-15 0h UT (HJD):",[round(Tmax+(E+k)/f_fin+2400000.5,4) for k in range(4)])
# SDSS phases with final ephemeris
S=TD['sdss']
for q in S:
    tt=q['hjd']-2400000.5; ph=((tt-Tmax)*f_fin)%1; sph=np.sqrt((sT/86400*f_fin)**2+(sf_fin*(tt-Tmax))**2)
    q['ph_final']=float(ph); q['eph_final']=float(sph); print(f"  SDSS {q['expo']} {q['state']}: phase from g max = {ph:.3f} +- {sph:.3f}; f_H = {q['f']:.2f}+-{q['ef']:.2f}")
json.dump(dict(Tmax_hjd=Tmax+2400000.5,sT_s=sT,f=f_fin,sf=sf_fin,P_h=P_h,P_d=1/f_fin,sP_s=sP_s,oc=pts.tolist(),sdss=S,gaia_n=int(ok.sum())),open(os.path.join(RUN,'ephemeris_final.json'),'w'),indent=1,default=float)
