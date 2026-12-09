from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import numpy as np, json, os
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation, AltAz, get_sun
import astropy.units as u
RUN=RESULTS
TD=json.load(open(os.path.join(RUN,'timedomain.json'))); L=np.load(os.path.join(RUN,'lc_arrays.npz'))
f0=TD['f']; sf0=TD['f_err_boot']; T0=TD['T0']; phmax=TD['phmax']; coef=np.array(TD['coef'])
def tmpl(ph):
    a1,b1,a2,b2=coef[0:4]; return a1*np.cos(2*np.pi*ph)+b1*np.sin(2*np.pi*ph)+a2*np.cos(4*np.pi*ph)+b2*np.sin(4*np.pi*ph)
def offs(tt,mm,ee,groups):
    grid=np.linspace(-0.3,0.3,601); chs=[]
    for d in grid:
        T=tmpl((f0*(tt-T0)-d)%1); X=np.vstack([(groups==g).astype(float) for g in np.unique(groups)]+[T]).T
        cc=np.linalg.lstsq(X/ee[:,None],mm/ee,rcond=None)[0]; chs.append(np.sum((mm/ee-(X/ee[:,None])@cc)**2))
    chs=np.array(chs); k=np.argmin(chs); s2=max(1,chs[k]/(len(mm)-len(np.unique(groups))-2)); w=grid[(chs-chs[k])/s2<1]
    return grid[k],(w.max()-w.min())/2+0.0025
gd,ge=offs(L['tg'],L['gm'],L['ge'],np.zeros(len(L['gm']))); pdd,pe=offs(L['tp'],L['pm'],L['pe'],L['pf'])
ge=np.hypot(ge,0.004)  # BJD_TCB vs HJD_UTC + G-vs-g template systematics
tz=L['t'].mean(); sz=np.hypot(sf0*abs(tz-T0),0.003)
pts=np.array([[tz,0.0,sz],[L['tg'].mean(),gd,ge],[L['tp'].mean(),pdd,pe]])
print("O-C vs ZTF-only ephemeris (MJD, cycles, err): ",np.round(pts,4).tolist())
# combine: prior on frequency from ZTF (f0, sf0) + phase offsets -> fit dphi0 (at T0) and df
W=1/pts[:,2]**2; X=np.vstack([np.ones(3),pts[:,0]-T0]).T
# add frequency prior as pseudo-observation: df = 0 +- sf0
A=np.vstack([X*np.sqrt(W)[:,None],[0,1/sf0]]); b=np.r_[pts[:,1]*np.sqrt(W),0]
cov=np.linalg.inv(A.T@A); sol=cov@A.T@b; chi2=np.sum((A@sol-b)**2)
f_fin=f0-sol[1]   # phase model: f0(t-T0)-d, with d = d0 + df*(t-T0) => effective f = f0 - df
sf_fin=np.sqrt(cov[1,1]); P_h=24/f_fin; sP_s=86400/f_fin**2*sf_fin
Tmax=T0+(phmax+sol[0])/f0  # epoch of g maximum near T0 (MJD, HJD-based)
sT=np.sqrt(cov[0,0])/f_fin*86400
print(f"FINAL ephemeris: HJD(g max) = {Tmax+2400000.5:.5f} +- {sT/86400:.5f} d ({sT:.0f} s) ; f = {f_fin:.7f} +- {sf_fin:.7f} c/d ; P = {P_h:.6f} h = {1/f_fin:.8f} d +- {sP_s:.3f} s ; chi2 of 3 O-C points + prior = {chi2:.2f}")
for date in ['2027-03-15','2027-05-15','2027-07-15','2028-05-15']:
    t=Time(date).mjd; n=(t-Tmax)*f_fin; sph=np.sqrt((sT/86400*f_fin)**2+(sf_fin*(t-Tmax))**2)
    print(f"  {date}: cycle E={n:.0f}, phase error = {sph:.4f} cycles = {sph/f_fin*1440:.1f} min")
# next maxima on a sample night
for date in ['2027-05-15']:
    t=Time(date+'T00:00:00').mjd; E=np.ceil((t-Tmax)*f_fin); mx=[Tmax+(E+k)/f_fin for k in range(5)]
    print("  predicted g-maxima (HJD-2400000.5) after",date,":",[round(x,4) for x in mx])
# visibility 2027 from La Palma / Kitt Peak / Mauna Kea / Paranal: hours per night with airmass<2 during astronomical night
c=SkyCoord(232.03418*u.deg,21.646378*u.deg)
sites={'La Palma':EarthLocation(lat=28.76*u.deg,lon=-17.88*u.deg,height=2396*u.m),'Kitt Peak/MMT':EarthLocation(lat=31.96*u.deg,lon=-111.6*u.deg,height=2096*u.m),'Maunakea':EarthLocation(lat=19.82*u.deg,lon=-155.47*u.deg,height=4200*u.m),'Paranal':EarthLocation(lat=-24.63*u.deg,lon=-70.40*u.deg,height=2635*u.m)}
for name,loc in sites.items():
    out=[]
    for mon in ['2027-02-15','2027-03-15','2027-04-15','2027-05-15','2027-06-15','2027-07-15','2027-08-15']:
        t0=Time(mon+'T12:00:00')-loc.lon.deg/360*u.day  # local noon approx
        ts=t0+np.linspace(0,1,289)*u.day; fr=AltAz(obstime=ts,location=loc)
        sun=get_sun(ts).transform_to(fr).alt.deg; alt=c.transform_to(fr).alt.deg
        ok=(sun<-18)&(alt>30); out.append(f"{mon[5:7]}:{ok.sum()*5/60:.1f}h")
    print(f"  {name}: hours/night with target airmass<2 in astronomical darkness:",", ".join(out))
# ETC: photon-noise estimate for S/N per Angstrom at 4500 A and 6560 A
gAB=18.42; Fnu=3631e-23*10**(-0.4*gAB)
def nph(lam,Fnu_lam): return Fnu_lam*3e18/lam**2/(6.626e-27*3e18/lam)   # photons/s/cm2/A
# use the hot-WD slope: F_nu roughly proportional to lam^-0.7 between 4500-6600 for 30 kK (from model-like shape)
fn45=Fnu*(4500/4810)**(-0.9); fn66=Fnu*(6560/4810)**(-0.9)
sky_ab_arcsec=22.0  # dark sky ~22 mag/arcsec2 (g); aperture 1.0x2.0 arcsec
inst={'NOT 2.56m ALFOSC (gr#18/#7, R~1000)':(2.56,0.14),'APO 3.5m KOSMOS (R~2000)':(3.5,0.14),'WHT 4.2m ISIS R600B (R~2500-4000)':(4.2,0.14),'SOAR 4.1m Goodman 930 (R~3000)':(4.1,0.15),
      'MMT 6.5m Blue Channel 500 (R~2500)':(6.5,0.15),'Gemini-N 8.1m GMOS B480 (R~1500-3000)':(8.1,0.18),'GTC 10.4m OSIRIS+ R2000B':(10.4,0.15),'Keck 10m LRIS-B 600/4000 (R~1800)':(10.0,0.28),'HET 10m LRS2-B (R~1900, eff. aperture 9.2m)':(9.2,0.12)}
rows=[]
for k,(D,eta) in inst.items():
    Aeff=np.pi*(D*100/2)**2*0.85
    s=nph(4500,fn45)*Aeff*eta*0.75   # 0.75 slit loss
    sky=nph(4500,3631e-23*10**(-0.4*sky_ab_arcsec))*Aeff*eta*2.0
    t20=None
    for tt in np.arange(60,3601,30):
        sn=s*tt/np.sqrt(s*tt+sky*tt+ (3.5**2)*4)  # RN 3.5 e-, 4 pix/A-ish
        if sn>=20: t20=tt; break
    sn_900=s*900/np.sqrt(s*900+sky*900+49)
    rows.append((k,t20,sn_900)); print(f"  {k}: t(S/N=20 per A @4500)={t20 if t20 else '>3600'} s ; S/N per A in 900 s = {sn_900:.1f}; phase smearing of 900 s = {900/86400*f_fin:.3f} cycles")
json.dump(dict(Tmax_hjd=Tmax+2400000.5,sT_s=sT,f=f_fin,sf=sf_fin,P_h=P_h,sP_s=sP_s,oc=pts.tolist(),etc=rows),open(os.path.join(RUN,'followup_etc.json'),'w'),indent=1,default=str)
