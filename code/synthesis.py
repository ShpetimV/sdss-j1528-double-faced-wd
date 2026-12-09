from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import sys, os, json, io, numpy as np
from fitlib import *
from scipy.stats import spearmanr
RUN=RESULTS; A=ARCH
TD=json.load(open(os.path.join(RUN,'timedomain.json'))); FIT=json.load(open(os.path.join(RUN,'composite_fit.json')))
fb=TD['f']+TD['df_corr']; T0=TD['T0']; phmax=TD['phmax']; coef=np.array(TD['coef'])
def tmpl(b,ph):
    j=['zg','zr','zi'].index(b); a1,b1,a2,b2=coef[4*j:4*j+4]; return a1*np.cos(2*np.pi*ph)+b1*np.sin(2*np.pi*ph)+a2*np.cos(4*np.pi*ph)+b2*np.sin(4*np.pi*ph)
# ---- Gaia DR3 epoch photometry (VizieR I/355/epphot; frozen copy in data/photometry, see fetch_data.py) ----
try:
    text=open(os.path.join(A,'gaia_epphot_vizier_full.tsv'),encoding='utf-8').read()
    rows=[];hdr=None
    for L in text.splitlines():
        if not L or L.startswith('#'): continue
        if hdr is None: hdr=[h.strip() for h in L.split('\t')]; continue
        p=L.split('\t')
        try: rows.append([float(x) if x.strip() not in ('',) else np.nan for x in p])
        except: pass
    G={h:np.array([rw[i] for rw in rows]) for i,h in enumerate(hdr)}
    ok=np.isfinite(G['Gmag'])&np.isfinite(G['TimeG'])&(G['FG']>0)
    tg=G['TimeG'][ok]+2455197.5-2400000.5; gm=G['Gmag'][ok]; ge=np.maximum(1.0857*G['e_FG'][ok]/G['FG'][ok],0.005)
    grid=np.linspace(-0.5,0.5,401); res=[]
    for d in grid:
        T=tmpl('zg',(fb*(tg-T0)-d)%1); X=np.vstack([np.ones_like(T),T]).T
        cc=np.linalg.lstsq(X/ge[:,None],gm/ge,rcond=None)[0]; res.append((np.sum((gm/ge-(X/ge[:,None])@cc)**2),cc[1]))
    chs=np.array([x[0] for x in res]); k=np.argmin(chs); s2=max(1,chs[k]/(len(gm)-3)); within=grid[(chs-chs[k])/s2<1]
    chi0=np.sum(((gm-np.average(gm,weights=1/ge**2))/ge)**2)
    gaia=dict(n=int(ok.sum()),mjd=[float(tg.min()),float(tg.max())],offset=float(grid[k]),err=float((within.max()-within.min())/2+0.0025),amp=float(res[k][1]),dchi2=float((chi0-chs[k])/s2))
    print("Gaia DR3 G epochs:",gaia)
except Exception as ex: gaia={'error':str(ex)[:200]}; print('gaia err',ex); tg=gm=ge=None
# ---- SDSS phases (refined ephemeris) & f ----
S=TD['sdss']; ph=np.array([q['ph_ref'] for q in S]); f=np.array([q['f'] for q in S]); ef=np.array([q['ef'] for q in S]); st=[q['state'] for q in S]
phc=((ph+0.5)%1)-0.5   # centred on max light at 0
dm=tmpl('zg',(ph+phmax)%1)
rho_obs=spearmanr(f,-dm)[0]
# chance alignment MC (i) 3 independent random visit phases; (ii) one global random shift (ephemeris fixes relative phases)
rng=np.random.default_rng(42); vis=np.array([0,0,0,1,1,1,2,2]); off=ph-np.array([ph[vis==v][0] for v in vis])
N=100000; U=rng.random((N,3)); PH=(U[:,vis]+off[None,:])%1; DM=tmpl('zg',(PH+phmax)%1)
from scipy.stats import rankdata
rf=rankdata(f); 
def spear_rows(M):
    R=np.apply_along_axis(rankdata,1,-M); R=R-R.mean(1,keepdims=True); a=rf-rf.mean(); return (R@a)/np.sqrt((R**2).sum(1)*(a**2).sum())
rho_mc=spear_rows(DM); p_indep=float(np.mean(rho_mc>=rho_obs-1e-12))
sh=np.linspace(0,1,2001,endpoint=False); DM2=tmpl('zg',((ph[None,:]+sh[:,None])+phmax)%1); rho_sh=spear_rows(DM2); p_shift=float(np.mean(rho_sh>=rho_obs-1e-12))
D=TD['duty_half']; p_window=D*(1-D)**2
print(f"Spearman(f, brightness) observed = {rho_obs:.3f}; chance p: independent visit phases = {p_indep:.4f}; global phase shift = {p_shift:.4f}; simple window D(1-D)^2 = {p_window:.3f} (D={D:.2f})")
# ---- colour amplitudes: composition vs temperature vs reflection ----
s=sigs[0]; bands={'g':(4100,5500),'r':(5600,7300),'i':(7100,8700)}
def synth(F): return {b:np.trapezoid((F*WG)[(WG>lo)&(WG<hi)],WG[(WG>lo)&(WG<hi)])/np.trapezoid(WG[(WG>lo)&(WG<hi)],WG[(WG>lo)&(WG<hi)]) for b,(lo,hi) in bands.items()}
phys={}
for Te in [27000,32500]:
    FH=synth(interp_model(s,'DA',Te,7.8)); FHe=synth(interp_model(s,'HE',Te,7.8,300)); FHe2=synth(interp_model(s,'HE',Te+2000,7.8,300))
    for fm in [0.6,1.0]:
        dmc={b:-2.5*np.log10((fm*FH[b]+(1-fm)*FHe[b])/FHe[b]) for b in bands}
        phys[f'comp_T{Te}_f{fm}']=(dmc['g'],dmc['r']/dmc['g'],dmc['i']/dmc['g'])
    dmt={b:-2.5*np.log10(FHe2[b]/FHe[b]) for b in bands}; phys[f'tempspot_T{Te}_dT2000']=(dmt['g'],dmt['r']/dmt['g'],dmt['i']/dmt['g'])
    def bb(T): 
        lam=WG*1e-8; return 1/lam**5/(np.exp(1.4388/(lam*T))-1)
    Fd=synth(bb(5000)-bb(3000)); Fw=FHe
    rr={b:Fd[b]/Fw[b] for b in bands}; phys[f'reflection_T{Te}']=(np.nan,rr['r']/rr['g'],rr['i']/rr['g'])
obs=(TD['amps']['zg'][0],TD['amps']['zr'][0]/TD['amps']['zg'][0],TD['amps']['zi'][0]/TD['amps']['zg'][0])
print("amplitude ratios [dm_g, r/g, i/g]: observed (semi-amps)",np.round(obs,3))
for k,v in phys.items(): print(f"   {k}: dm_g={v[0]:+.3f}  r/g={v[1]:.2f}  i/g={v[2]:.2f}")
# f vs predicted brightness slope
X=np.vstack([np.ones_like(f),f]).T; W=1/ef**2; cv=np.linalg.inv((X*W[:,None]).T@X); sl=cv@(X*W[:,None]).T@dm
print(f"template dm_g vs f_H: slope = {sl[1]:.3f} mag per unit f (+-{np.sqrt(cv[1,1]):.3f} formal); composition-only model slope at T=32500: {phys['comp_T32500_f1.0'][0]:.3f}, at 27000: {phys['comp_T27000_f1.0'][0]:.3f}")
json.dump(dict(gaia=gaia,rho_obs=rho_obs,p_indep=p_indep,p_shift=p_shift,p_window=p_window,phys={k:list(map(float,v)) for k,v in phys.items()},obs_amp=list(map(float,obs)),slope_dm_f=[float(sl[1]),float(np.sqrt(cv[1,1]))]),open(os.path.join(RUN,'synthesis.json'),'w'),indent=1,default=float)
