from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import numpy as np, os, json, glob
import tarfile
BASE=WORK
# unpack the two public Tremblay grids downloaded by fetch_data.py (work/models_raw -> work/models_x)
for fn,sub in [('he-grid_v3.tar','he1d'),('grid_3d_new_v4.tar.gz','da3d')]:
    out=os.path.join(BASE,'models_x',sub); os.makedirs(out,exist_ok=True)
    if not os.listdir(out):
        with tarfile.open(os.path.join(BASE,'models_raw',fn)) as tf: tf.extractall(out,filter='data')
def parse(p):
    with open(p,'r',errors='replace') as f: lines=f.read().splitlines()
    N=int(lines[0].split()[0]); i=1; wl=[]
    while len(wl)<N: wl+= [float(x) for x in lines[i].split()]; i+=1
    wl=np.array(wl); T=[]; FL=[]
    while i<len(lines):
        hdr=lines[i]; i+=1
        if 'temperature' not in hdr: continue
        fl=[]
        while len(fl)<N and i<len(lines):
            fl+= [float(x.replace('D','E')) for x in lines[i].split()]; i+=1
        T.append(float(hdr.split('=')[1].split()[0])); FL.append(fl)
    return wl,np.array(T),np.array(FL)
# common working wavelength grid: uniform ln-lambda, 3600-9600 A, 10 km/s steps
c=299792.458; dln=10/c; LN=np.arange(np.log(3600),np.log(9600),dln); WG=np.exp(LN)
store={}
sig=5.670374e-5
for kind,pattern in [('DA',os.path.join(BASE,'models_x','da3d','*_3D')),('HE',os.path.join(BASE,'models_x','he1d','models','*_ML125'))]:
    for p in sorted(glob.glob(pattern)):
        name=os.path.basename(p); lg=int(name[:3])/100
        if lg<6.9 or lg>9.1: continue
        y=None if kind=='DA' else int(name.split('_')[1])
        wl,T,FL=parse(p)
        sel=(T>=15000)&(T<=40000)
        # flux check: 4pi int H_nu dnu / sigma T^4
        nu=c*1e13/wl  # Hz (c in A/s = 2.998e18)
        nu=2.99792458e18/wl
        chk=[4*np.pi*np.trapezoid(FL[j][::-1],nu[::-1])/(sig*T[j]**4) for j in np.where(sel)[0][:1]]
        # convert H_nu -> F_lambda (arbitrary common constant): H_nu * c/lambda^2
        Fl=FL[sel]*2.99792458e18/wl**2
        Fg=np.array([np.interp(WG,wl,f) for f in Fl])
        key=(kind,lg,y); store[key]=(T[sel],Fg.astype(np.float32))
        print(kind,name,'logg',lg,'y',y,'Teffs',T[sel].min(),'-',T[sel].max(),'n',sel.sum(),'step',np.unique(np.diff(T[sel]))[:3],'4piIntHnu/sT4=%.3f'%chk[0])
np.savez_compressed(os.path.join(BASE,'model_grids_lnl.npz'),WG=WG,keys=json.dumps([list(k) for k in store]),**{f"T{i}":v[0] for i,v in enumerate(store.values())},**{f"F{i}":v[1] for i,v in enumerate(store.values())})
print('saved',len(store),'grids')
