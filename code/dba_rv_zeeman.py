from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import sys, os, json, time, numpy as np
from fitlib import *
RUN=RESULTS
FIT=json.load(open(os.path.join(RUN,'composite_fit.json')))
RV0={int(k):v for k,v in FIT['RV'].items()}; TB,GB,YB=FIT['best']['Teff'],FIT['best']['logg'],int(FIT['best']['yHe'])
fbest={int(k):v[0] for k,v in FIT['main']['per_exp'].items()}
out={}
# ---------- (1) homogeneous DBA with log(H/He) free per exposure, common Teff/logg ----------
t0=time.time()
LY=np.arange(-8,-1.99,0.25); TE=np.arange(24000,36001,1000); LGs=np.arange(7.4,8.41,0.1)
S=np.zeros((len(TE),len(LGs))); bestly={}
for a,te in enumerate(TE):
    for b,lg in enumerate(LGs):
        tot=0
        for e in order_ids:
            cache={cm:(EXP[e][cm]['w']/(1+RV0[e]/c), round(EXP[e][cm]['sig'],6)) for cm in ['b1','r1']}
            base={cm:{ly:np.log(interp_model(cache[cm][1],'HE',te,lg,YCODE[ly])) for ly in (-8.0,-5.0,-2.0)} for cm in ['b1','r1']}
            chs=[]
            for ly in LY:
                j=0 if ly<=-5 else 1; p0,p1=[(-8.0,-5.0),(-5.0,-2.0)][j]; t=(ly-p0)/(p1-p0)
                M={cm:np.interp(cache[cm][0],WG,np.exp((1-t)*base[cm][p0]+t*base[cm][p1])) for cm in ['b1','r1']}
                chs.append(chi2_single(e,M))
            k=int(np.argmin(chs)); tot+=chs[k]; bestly[(a,b,e)]=(LY[k],chs[k])
        S[a,b]=tot
a,b=np.unravel_index(np.argmin(S),S.shape)
print(f"DBA homogeneous: best common Teff={TE[a]} logg={LGs[b]:.1f} total chi2={S.min():.1f}  (composite best total {FIT['scan'][str(YB)][2]:.1f})  {time.time()-t0:.0f}s")
comp_chi={}
for e in order_ids:
    ch=chi2_f(e,models_at(e,TB,GB,YB,RV0[e])); comp_chi[e]=ch.min()
print(" per exposure: state, best logy(DBA), chi2_DBA - chi2_composite:")
for e in order_ids:
    ly,chd=bestly[(a,b,e)]; print(f"   {e} {EXP[e]['state']}: logH/He={ly:+.2f}  dchi2={chd-comp_chi[e]:+.1f}")
out['dba']=dict(Teff=float(TE[a]),logg=float(LGs[b]),chi2_total=float(S.min()),per_exp={str(e):[float(bestly[(a,b,e)][0]),float(bestly[(a,b,e)][1]-comp_chi[e])] for e in order_ids})
# ---------- (2) RVs: separate velocities for H and He components ----------
def chi2_vv(e,vH,vHe,te=TB,lg=GB):
    mods={}
    for cm in ['b1','r1']:
        d=EXP[e][cm]; s=round(d['sig'],6)
        mods[cm]=(np.interp(d['w']/(1+vH/c),WG,MHc[(s,'H')]), np.interp(d['w']/(1+vHe/c),WG,MHc[(s,'He')]))
    return chi2_f(e,mods).min()
MHc={}
for s in sigs: MHc[(s,'H')]=interp_model(s,'DA',TB,GB,None); MHc[(s,'He')]=interp_model(s,'HE',TB,GB,YB)
VG=np.arange(-200,301,10.0); rvres={}
t0=time.time()
for e in order_ids:
    C=np.array([[chi2_vv(e,vh,vhe) for vhe in VG] for vh in VG])
    i,j=np.unravel_index(np.argmin(C),C.shape)
    dof=npix(e)-13; s2=max(1,C.min()/dof)
    # profile errors: 1D profiles
    profH=C.min(axis=1); profHe=C.min(axis=0)
    def err(prof,k):
        jj=slice(max(k-3,0),k+4); p=np.polyfit(VG[jj],prof[jj],2); vb=-p[1]/(2*p[0]); return vb,np.sqrt(s2/p[0]) if p[0]>0 else np.nan
    vH,evH=err(profH,i); vHe,evHe=err(profHe,j)
    rvres[e]=(vH,evH,vHe,evHe)
    print(f"  RV {e} {EXP[e]['state']}: v_H={vH:7.1f}±{evH:5.1f}  v_He={vHe:7.1f}±{evHe:5.1f}  (f={fbest[e]:.2f})")
print(f"  ({time.time()-t0:.0f}s)")
out['rv_two_component']={str(e):[float(x) for x in v] for e,v in rvres.items()}
# injection test of RV precision (common velocity), 20 realisations per exposure
rng=np.random.default_rng(42); inj={}
for e in order_ids:
    mods=models_at(e,TB,GB,YB,RV0[e]); _,bm={},{}
    # best-fit model spectrum at f best
    M={cm:fbest[e]*mods[cm][0]+(1-fbest[e])*mods[cm][1] for cm in ['b1','r1']}
    ch,mf=chi2_single(e,M,return_model=True)
    vs=[]; vgrid=np.arange(-150,151,5.0)+RV0[e]
    saved={cm:EXP[e][cm]['f'].copy() for cm in ['b1','r1']}
    for r in range(20):
        for cm in ['b1','r1']: EXP[e][cm]['f']=mf[cm]+rng.normal(0,1,len(mf[cm]))/np.sqrt(EXP[e][cm]['iv'])
        prof=np.array([chi2_f(e,models_at(e,TB,GB,YB,v)).min() for v in vgrid]); k=np.argmin(prof)
        jj=slice(max(k-3,0),k+4); p=np.polyfit(vgrid[jj],prof[jj],2); vs.append(-p[1]/(2*p[0]))
    for cm in ['b1','r1']: EXP[e][cm]['f']=saved[cm]
    inj[e]=(np.mean(vs)-RV0[e],np.std(vs))
print("  injection RV bias/scatter (km/s):",{e:(round(v[0],1),round(v[1],1)) for e,v in inj.items()})
out['rv_injection']={str(e):[float(x) for x in v] for e,v in inj.items()}
# ---------- (3) Zeeman limit from H-state exposures ----------
Hs=[e for e in order_ids if EXP[e]['state']=='H11']
BG=[0,0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.75,1.0,1.5,2.0]; zc=[]
for B in BG:
    zc.append(sum(chi2_f(e,models_at(e,TB,GB,YB,RV0[e],zeeman_B=B)).min() for e in Hs))
zc=np.array(zc); s2=max(1,zc.min()/sum(npix(e)-13 for e in Hs))
dz=(zc-zc.min())/s2
print("  Zeeman (H-state, joint): B[MG] vs dchi2/s2:",[f"{B}:{d:.1f}" for B,d in zip(BG,dz)])
Bbest=BG[int(np.argmin(zc))]
lim=[B for B,d in zip(BG,dz) if B>Bbest and d>9]; print("  best B=",Bbest,"; 3-sigma upper limit (dchi2>9) B <",lim[0] if lim else '>2')
out['zeeman']=dict(B=BG,dchi2=[float(x) for x in dz],best=Bbest,upper3sig=(lim[0] if lim else None))
json.dump(out,open(os.path.join(RUN,'dba_rv_zeeman.json'),'w'),indent=1,default=float)
