from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import sys, os, json, numpy as np
from fitlib import *
from scipy.ndimage import median_filter, uniform_filter1d
RUN=RESULTS
FIT=json.load(open(os.path.join(RUN,'composite_fit.json'))); TB,GB,YB=FIT['best']['Teff'],FIT['best']['logg'],int(FIT['best']['yHe'])
RV0={int(k):v for k,v in FIT['RV'].items()}
E=np.load(os.path.join(BASE,'exposures.npz')); meta=json.loads(str(E['meta']))
raw={}
for i,m in enumerate(meta): raw[(m['expo'],m['cam'])]=dict(w=E[f'w{i}'],f=E[f'f{i}'],iv=E[f'iv{i}'],sky=E[f'sky{i}'],calib=E[f'calib{i}'],state=m['state'],file=m['file'])
def med(d,a,b,key='f'):
    m=(d['w']>a)&(d['w']<b)&(d['iv']>0); return np.median(d[key][m])
out={'calib_hp':{},'sky':{}}
print("(b) calibration-vector ratios (exposure / plate mean, common grid): smooth range and line-scale residual at Balmer lines:")
for fn in ['spec-2161','spec-3949']:
    exps=[e for e in order_ids if raw[(e,'b1')]['file'].startswith(fn)]
    for cam in ['b1','r1']:
        wc=raw[(exps[0],cam)]['w']; wc=wc[(wc>3850)&(wc<9000)]
        C={e:np.interp(wc,raw[(e,cam)]['w'],raw[(e,cam)]['calib']) for e in exps}
        ref=np.mean([C[e] for e in exps],axis=0)
        for e in exps:
            rat=C[e]/ref; smooth=median_filter(rat,301); hp=rat/smooth-1
            lines=[4862.68,4341.68,4102.89] if cam=='b1' else [6564.61]
            vals=[np.nanmean(hp[(wc>L-30)&(wc<L+30)])*100 for L in lines if (wc.min()<L-30 and wc.max()>L+30)]
            rngp=(np.nanmax(smooth)-np.nanmin(smooth))*100
            out['calib_hp'][f"{e}_{cam}"]=(rngp,vals)
            print(f"  {e} {cam} {EXP[e]['state']}: smooth ratio range {rngp:.1f}%  line-scale residual at Balmer: "+", ".join(f"{v:+.2f}%" for v in vals))
print("(c) sky diagnostics per exposure:")
def ew_simple(w,f,L,hw,c1,c2):
    m=(w>L-hw)&(w<L+hw); a=(w>c1[0])&(w<c1[1]); b=(w>c2[0])&(w<c2[1])
    x1,y1=w[a].mean(),np.median(f[a]); x2,y2=w[b].mean(),np.median(f[b]); cont=y1+(y2-y1)*(w[m]-x1)/(x2-x1)
    return np.sum((1-f[m]/cont)*np.gradient(w)[m])
def resid(d,L):
    m=(d['w']>L-4)&(d['w']<L+4); cm=((d['w']>L-25)&(d['w']<L-8))|((d['w']>L+8)&(d['w']<L+25))
    if m.sum()<3: return np.nan
    return np.sum(d['f'][m]-np.median(d['f'][cm]))/np.sum(d['sky'][m]-np.median(d['sky'][cm]))
for e in order_ids:
    b=raw[(e,'b1')]; r=raw[(e,'r1')]
    so_hb=med(b,4840,4885,'sky')/med(b,4840,4885); so_ha=med(r,6540,6590,'sky')/med(r,6540,6590); so_he=med(b,4460,4485,'sky')/med(b,4460,4485)
    ewsky_hb=ew_simple(b['w'],uniform_filter1d(b['sky'],5),4862.68,25,(4800,4830),(4895,4915))
    ewsky_hg=ew_simple(b['w'],uniform_filter1d(b['sky'],5),4341.68,20,(4300,4320),(4360,4380))
    r5577=resid(b,5578.9) if b['w'].max()>5590 else np.nan; r6300=resid(r,6302.0)
    out['sky'][e]=(so_hb,so_ha,so_he,ewsky_hb,ewsky_hg,r5577,r6300)
    print(f"  {e} {EXP[e]['state']}: sky/obj @Hb={so_hb:.2f} @Ha={so_ha:.2f} @HeI4471={so_he:.2f} | sky EW(Hb)={ewsky_hb:+.2f} EW(Hg)={ewsky_hg:+.2f} A | 5577 resid={r5577:+.3f} 6300 resid={r6300:+.3f} (frac of sky line)")
from fitlib import zeeman_broaden
def models_he_B(e,B):
    o={}
    for cm in ['b1','r1']:
        d=EXP[e][cm]; s=round(d['sig'],6); wr=d['w']/(1+RV0[e]/c)
        o[cm]=(np.interp(wr,WG,interp_model(s,'DA',TB,GB)),np.interp(wr,WG,zeeman_broaden(interp_model(s,'HE',TB,GB,YB),B)))
    return o
Hes=[e for e in order_ids if EXP[e]['state']!='H11']; BG=[0,0.1,0.2,0.3,0.5,0.75,1.0,1.5,2.0]
zc=np.array([sum(chi2_f(e,models_he_B(e,B)).min() for e in Hes) for B in BG]); s2=max(1,zc.min()/sum(npix(e)-13 for e in Hes)); dz=(zc-zc.min())/s2
print("(d) Zeeman on He I (He-state, joint) B[MG]:dchi2 ->",[f"{B}:{d:.1f}" for B,d in zip(BG,dz)])
out['zeeman_he']=dict(B=BG,dchi2=dz.tolist())
json.dump(out,open(os.path.join(RUN,'calib_sky.json'),'w'),indent=1,default=float)
