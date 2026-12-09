from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import numpy as np, os, json, time
from numpy.polynomial import legendre as Lg
BASE=WORK; RUN=RESULTS
c=299792.458
G=np.load(os.path.join(BASE,'model_grids_lnl.npz')); WG=G['WG']; keys=[tuple(k) for k in json.loads(str(G['keys']))]
grids={k:(G[f"T{i}"],G[f"F{i}"].astype(float)) for i,k in enumerate(keys)}
E=np.load(os.path.join(BASE,'exposures.npz')); meta=json.loads(str(E['meta']))
# ---- pair cameras per exposure, masks ----
BAD=[(5572,5583),(5888,5900),(6295,6305),(6360,6368),(6865,6960),(7160,7330)]
def rng(m): 
    leg=m['file'].startswith('spec-2161')
    return ((3830,6100) if leg else (3800,6250)) if m['cam']=='b1' else (5950,7550)
EXP={}
for i,m in enumerate(meta):
    w=E[f'w{i}'];f=E[f'f{i}'];iv=E[f'iv{i}'];wd=E[f'wdisp{i}']
    lo,hi=rng(m); sel=(w>lo)&(w<hi)&(iv>0)
    for a,b in BAD: sel&=~((w>a)&(w<b))
    # clip extreme outliers (cosmics) relative to running median
    from scipy.ndimage import median_filter
    mf=median_filter(f,25); r=(f-mf)*np.sqrt(iv); sel&=np.abs(r)<6
    sig_ln=np.median(wd[sel])*1e-4*np.log(10)
    x=(w[sel]-lo)/(hi-lo)*2-1
    EXP.setdefault(m['expo'],{'state':m['state'],'hjd':m['hjd']})[m['cam']]=dict(w=w[sel],f=f[sel],iv=iv[sel],x=x,sig=sig_ln)
order_ids=sorted(EXP,key=lambda k:EXP[k]['hjd'])
print('exposures:',[(k,EXP[k]['state'],len(EXP[k]['b1']['w']),len(EXP[k]['r1']['w']),round(EXP[k]['b1']['sig']*c,1),round(EXP[k]['r1']['sig']*c,1)) for k in order_ids])
# ---- convolution cache per distinct sigma ----
dln=np.log(WG[1]/WG[0])
def conv(F,sig):
    n=int(np.ceil(4*sig/dln)); k=np.exp(-0.5*(np.arange(-n,n+1)*dln/sig)**2); k/=k.sum()
    return np.apply_along_axis(lambda r: np.convolve(r,k,mode='same'),-1,F)
sigs=sorted(set(round(EXP[e][cm]['sig'],6) for e in EXP for cm in ['b1','r1']))
CONV={}
for s in sigs:
    for k,(T,F) in grids.items(): CONV[(s,)+k]=conv(np.log(F),s)  # convolve log flux? no -> convolve flux
for s in sigs:
    for k,(T,F) in grids.items(): CONV[(s,)+k]=np.log(conv(F,s))
def interp_model(s,kind,teff,logg,y=None):
    lgs=np.array(sorted(set(k[1] for k in grids if k[0]==kind)))
    j=np.clip(np.searchsorted(lgs,logg)-1,0,len(lgs)-2); g0,g1=lgs[j],lgs[j+1]; tg=(logg-g0)/(g1-g0)
    out=0
    for gg,wg in [(g0,1-tg),(g1,tg)]:
        T,_=grids[(kind,gg,y)]; L=CONV[(s,kind,gg,y)]
        i=np.clip(np.searchsorted(T,teff)-1,0,len(T)-2); tt=(teff-T[i])/(T[i+1]-T[i])
        out=out+wg*((1-tt)*L[i]+tt*L[i+1])
    return np.exp(out)
def models_at(e,teff,logg,yHe,v):
    out={}
    for cm in ['b1','r1']:
        d=EXP[e][cm]; s=round(d['sig'],6); wr=d['w']/(1+v/c)
        MH=np.interp(wr,WG,interp_model(s,'DA',teff,logg,None)); MHe=np.interp(wr,WG,interp_model(s,'HE',teff,logg,yHe))
        out[cm]=(MH,MHe)
    return out
FGRID=np.linspace(-0.3,1.3,161)
def chi2_f(e,mods,order=5,fgrid=FGRID):
    tot=np.zeros(len(fgrid))
    for cm in ['b1','r1']:
        d=EXP[e][cm]; MH,MHe=mods[cm]; w=d['iv']; y=d['f']
        B=Lg.legvander(d['x'],order); D=MH-MHe
        G0=(B*(w*MHe*MHe)[:,None]).T@B; G1=(B*(w*MHe*D)[:,None]).T@B; G2=(B*(w*D*D)[:,None]).T@B
        h0=B.T@(w*y*MHe); h1=B.T@(w*y*D); yy=np.sum(w*y*y)
        Gf=G0[None]+2*fgrid[:,None,None]*G1[None]+(fgrid**2)[:,None,None]*G2[None]; hf=h0[None]+fgrid[:,None]*h1[None]
        cf=np.linalg.solve(Gf,hf[...,None])[...,0]; tot+=yy-np.einsum('ij,ij->i',hf,cf)
    return tot
def npix(e): return len(EXP[e]['b1']['w'])+len(EXP[e]['r1']['w'])
# ---- step 1: RVs at a reference model (f free) ----
t0=time.time(); RV={}
for e in order_ids:
    vs=np.arange(-250,251,5.0); best=[]
    for v in vs: best.append(chi2_f(e,models_at(e,27000,7.75,300,v)).min())
    best=np.array(best); j=np.argmin(best); jj=slice(max(j-3,0),j+4); p=np.polyfit(vs[jj],best[jj],2); RV[e]=-p[1]/(2*p[0])
print('RV (km/s, ref model, incl. grav. redshift):',{e:round(RV[e],1) for e in order_ids},' %.0fs'%(time.time()-t0))
# ---- step 2: grid over common Teff, logg with He comp = pure He; f per exposure free ----
def scan(yHe,order=5,TE=np.arange(20000,36001,500),LG=np.arange(7.0,9.01,0.1)):
    S=np.zeros((len(TE),len(LG))); 
    for a,te in enumerate(TE):
        for b,lg in enumerate(LG):
            S[a,b]=sum(chi2_f(e,models_at(e,te,lg,yHe,RV[e]),order).min() for e in order_ids)
    a,b=np.unravel_index(np.argmin(S),S.shape); return TE,LG,S,TE[a],LG[b]
res={}
for yHe in [300,80,50]:
    t0=time.time(); TE,LG,S,tb,gb=scan(yHe); res[yHe]=(tb,gb,S.min())
    print(f"He comp y={yHe}: best common Teff={tb:.0f} logg={gb:.2f} chi2={S.min():.1f} (N pix {sum(npix(e) for e in order_ids)})  {time.time()-t0:.0f}s")
    np.save(os.path.join(RUN,f'chi2map_y{yHe}.npy'),S)
yb=min(res,key=lambda k:res[k][2]); tb,gb,_=res[yb]
# ---- step 3: f per exposure with errors at best solution; systematic variants ----
def fvals(te,lg,yHe,order):
    out={}
    for e in order_ids:
        ch=chi2_f(e,models_at(e,te,lg,yHe,RV[e]),order); j=np.argmin(ch)
        jj=slice(max(j-4,0),j+5); p=np.polyfit(FGRID[jj],ch[jj],2); fb=-p[1]/(2*p[0]); cmin=np.polyval(p,fb)
        dof=npix(e)-2*(order+1)-1; s2=max(1,cmin/dof); ef=np.sqrt(s2/p[0])
        out[e]=(fb,ef,cmin/dof,ch[np.argmin(np.abs(FGRID-1))]-cmin, ch[np.argmin(np.abs(FGRID-0))]-cmin)
    return out
def summarize(tag,out):
    st={}
    for s in ['He06','H11','He11']:
        v=np.array([out[e][0] for e in order_ids if EXP[e]['state']==s]); ev=np.array([out[e][1] for e in order_ids if EXP[e]['state']==s])
        wm=np.sum(v/ev**2)/np.sum(1/ev**2); st[s]=(wm,1/np.sqrt(np.sum(1/ev**2)),np.sum((v-wm)**2/ev**2))
    he=[st['He06'],st['He11']]; hw=sum(x[0]/x[1]**2 for x in he)/sum(1/x[1]**2 for x in he); he_e=1/np.sqrt(sum(1/x[1]**2 for x in he))
    df=st['H11'][0]-hw; de=np.hypot(st['H11'][1],he_e)
    print(f"[{tag}] f per exp: "+" ".join(f"{out[e][0]:.2f}±{out[e][1]:.2f}" for e in order_ids)+" | "+" ".join(f"{s}:{v[0]:.3f}±{v[1]:.3f}(chi2int={v[2]:.1f})" for s,v in st.items())+f" | Delta f = {df:.3f}±{de:.3f} ({df/de:.1f} sigma)")
    return dict(per_exp={str(e):out[e] for e in order_ids},states={k:list(v) for k,v in st.items()},delta_f=df,delta_f_err=de)
ALL={'RV':RV,'best':{'yHe':yb,'Teff':tb,'logg':gb},'scan':{str(k):v for k,v in res.items()}}
ALL['main']=summarize(f'main y={yb} T={tb:.0f} g={gb:.2f} ord5',fvals(tb,gb,yb,5))
print('   reduced chi2 per exp:',[round(v[2],2) for v in ALL['main']['per_exp'].values()],' dchi2(f=1):',[round(v[3]) for v in ALL['main']['per_exp'].values()],' dchi2(f=0):',[round(v[4]) for v in ALL['main']['per_exp'].values()])
for o in [3,8]: ALL[f'ord{o}']=summarize(f'order {o}',fvals(tb,gb,yb,o))
for y in [300,80,50]:
    if y!=yb: ALL[f'y{y}']=summarize(f'He comp y={y} at own best',fvals(res[y][0],res[y][1],y,5))
ALL['gf21_H']=summarize('GF21 H sol 25051/7.65',fvals(25051,7.646,yb,5))
ALL['gf21_He']=summarize('GF21 He sol 29774/7.75',fvals(29774,7.751,yb,5))
json.dump(ALL,open(os.path.join(RUN,'composite_fit.json'),'w'),indent=1,default=float)
