from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import numpy as np, os, json
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation, get_body, get_sun, AltAz
import astropy.units as u
from scipy.optimize import least_squares
SP=SDSS
OUT=WORK; RUN=RESULTS
c=SkyCoord(232.03418*u.deg,21.646378*u.deg); apo=EarthLocation(lat=32.7803*u.deg,lon=-105.8203*u.deg,height=2788*u.m)
EX=[]
for fn in ['spec-2161-53878-0003.fits','spec-3949-55650-0316.fits']:
    h=fits.open(os.path.join(SP,fn))
    for k in range(4,len(h)):
        hd=h[k].header; d=h[k].data
        cam=hd['CAMERAS']; tb=hd['TAI-BEG']; te=hd['TAI-END']
        tmid=Time((tb+te)/2/86400.,format='mjd',scale='tai')
        hjd=(tmid.utc+tmid.light_travel_time(c,kind='heliocentric',location=apo)).jd
        w=10**d['loglam'].astype(float); f=d['flux'].astype(float); iv=d['ivar'].astype(float)*(d['mask']==0)
        EX.append(dict(file=fn,cam=cam,expo=int(hd['EXPOSURE']),mjd_mid=tmid.utc.mjd,hjd=hjd,exptime=hd['EXPTIME'],airmass=hd['AIRMASS'],seeing=hd.get('SEEING50',np.nan),helio=hd.get('HELIO_RV',np.nan),
                       w=w,f=f,iv=iv,sky=d['sky'].astype(float),calib=d['calib'].astype(float),wdisp=d['wdisp'].astype(float)))
def state(e):
    if e['mjd_mid']<54000: return 'He06'
    return 'H11' if e['mjd_mid']<55650 else 'He11'
for e in EX: e['state']=state(e)
np.savez_compressed(os.path.join(OUT,'exposures.npz'),meta=json.dumps([{k:v for k,v in e.items() if not isinstance(v,np.ndarray)} for e in EX]),
    **{f"{a}{i}":e[a] for i,e in enumerate(EX) for a in ['w','f','iv','sky','calib','wdisp']})
print("exposures:",[(e['cam'],e['expo'],e['state'],round(e['hjd']-2400000.5,4),round(e['airmass'],2),round(e['seeing'],2)) for e in EX])
for mjd,lab in [(53878.36,'2006-05-23'),(55649.465,'2011-03-29'),(55650.40,'2011-03-30')]:
    t=Time(mjd,format='mjd'); m=get_body('moon',t,apo); s=get_sun(t)
    elong=s.separation(m); illum=(1-np.cos(elong.rad))/2
    alt=m.transform_to(AltAz(obstime=t,location=apo)).alt.deg
    print(f"Moon {lab}: illum={illum:.2f}, sep from target={m.separation(c).deg:.0f} deg, moon alt={alt:.0f} deg")
LINES={'HeI4026':4027.33,'HeI4388':4389.16,'HeI4471':4472.73,'HeI4713':4714.47,'HeI4922':4923.30,'HeI5016':5017.08,'HeI5876':5877.25,'HeI6678':6679.99,'HeI7065':7067.14,
       'Ha':6564.61,'Hb':4862.68,'Hg':4341.68,'Hd':4102.89}
CW={k:(45 if k.startswith('HeI') else 110) for k in LINES}
def seg(e,lam0,W):
    m=(e['w']>lam0-W)&(e['w']<lam0+W)&(e['iv']>0)
    return e['w'][m],e['f'][m],e['iv'][m]
def fit_free(w,f,iv,lam0):
    def res(p): x=w-lam0; return (f-(p[0]+p[1]*x)*(1-p[2]*np.exp(-0.5*((x-p[3])/p[4])**2)))*np.sqrt(iv)
    p0=[np.median(f),0,0.1,0,8 if lam0<6000 else 10]
    r=least_squares(res,p0,bounds=([-np.inf,-np.inf,-1,-6,2],[np.inf,np.inf,1,6,40]))
    return r.x
def fit_fixed(w,f,iv,lam0,dl,sig):
    x=w-lam0; g=np.exp(-0.5*((x-dl)/sig)**2)
    A=np.vstack([np.ones_like(x),x,-g]).T*np.sqrt(iv)[:,None]; b=f*np.sqrt(iv)
    coef=np.linalg.lstsq(A,b,rcond=None)[0]; cov=np.linalg.inv(A.T@A)
    chi2=np.sum((b-A@coef)**2); dof=len(b)-3; s=max(1,np.sqrt(chi2/dof))
    c0,c1,D=coef; EW=D*sig*np.sqrt(2*np.pi)/c0
    J=np.array([-D*sig*np.sqrt(2*np.pi)/c0**2,0,sig*np.sqrt(2*np.pi)/c0]); eEW=np.sqrt(J@cov@J)*s
    return EW,eEW,chi2/dof
res_rows=[]; shapes={}
for L,lam0 in LINES.items():
    pool=[e for e in EX if e['w'].min()<lam0-CW[L] and e['w'].max()>lam0+CW[L]]
    if not pool: continue
    W=[];F=[];I=[]
    use=[e for e in pool if (e['state']=='H11')==(not L.startswith('HeI'))] or pool
    for e in use:
        w,f,iv=seg(e,lam0,CW[L]); med=np.median(f); W.append(w);F.append(f/med);I.append(iv*med**2)
    p=fit_free(np.concatenate(W),np.concatenate(F),np.concatenate(I),lam0); shapes[L]=(p[3],p[4],p[2])
    for e in pool:
        w,f,iv=seg(e,lam0,CW[L])
        if len(w)<30: continue
        EW,eEW,rchi=fit_fixed(w,f,iv,lam0,p[3],p[4])
        res_rows.append(dict(line=L,cam=e['cam'],expo=e['expo'],state=e['state'],mjd=round(e['mjd_mid'],4),EW=EW,eEW=eEW,rchi2=rchi))
json.dump(res_rows,open(os.path.join(RUN,'line_ews.json'),'w'),indent=0)
print("line shapes (shift A, sigma A, depth):",{k:tuple(np.round(v,2)) for k,v in shapes.items()})
print("\nPer-exposure EW (A) sorted by time [He06 x3, H11 x3, He11 x2]:")
for L in LINES:
    for cam in ['b1','r1']:
        rr=sorted([r for r in res_rows if r['line']==L and r['cam']==cam],key=lambda r:r['mjd'])
        if not rr: continue
        st={}
        for s in ['He06','H11','He11']:
            v=np.array([r['EW'] for r in rr if r['state']==s]); ev=np.array([r['eEW'] for r in rr if r['state']==s])
            if len(v): wm=np.sum(v/ev**2)/np.sum(1/ev**2); st[s]=(wm,1/np.sqrt(np.sum(1/ev**2)),np.sum((v-wm)**2/ev**2),len(v))
        He=[st[s] for s in ['He06','He11'] if s in st]; d=''
        if 'H11' in st and He:
            heW=np.sum([x[0]/x[1]**2 for x in He])/np.sum([1/x[1]**2 for x in He]); heE=1/np.sqrt(np.sum([1/x[1]**2 for x in He]))
            dd=st['H11'][0]-heW; de=np.hypot(st['H11'][1],heE); d=f"  H-He={dd:+.2f}±{de:.2f} ({dd/de:+.1f}sig)"
        print(f"{L:8s} {cam}: "+" ".join(f"{r['EW']:.2f}±{r['eEW']:.2f}" for r in rr)+" | "+" ".join(f"{s}:{v[0]:.2f}±{v[1]:.2f}(chi2={v[2]:.1f}/{v[3]-1})" for s,v in st.items())+d)
