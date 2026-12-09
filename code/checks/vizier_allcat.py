import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import requests, io, os, json, re
from astropy.io.votable import parse
H={'User-Agent':'j1528-repro/1.0 (research reproduction)'}
OUT=os.path.join(WORK, 'vizier'); os.makedirs(OUT,exist_ok=True)
RA,DEC=232.03418,21.646378
urls=["https://vizier.cds.unistra.fr/viz-bin/votable","https://vizier.cfa.harvard.edu/viz-bin/votable"]
txt=None
for u in urls:
    try:
        r=requests.get(u,params={'-c':f'{RA} {DEC}','-c.rs':'3','-out.max':'3','-out.all':'1'},headers=H,timeout=300)
        if r.status_code==200 and len(r.content)>2000: txt=r.content; print('ok',u,len(r.content)); break
        else: print('fail',u,r.status_code,len(r.content))
    except Exception as e: print('err',u,str(e)[:120])
open(os.path.join(OUT,'allcat_3as.vot'),'wb').write(txt or b'')
vt=parse(io.BytesIO(txt)) if txt else None
tabs=[]
if vt:
    for res in vt.resources:
        for t in res.tables:
            tabs.append(t)
    print('n tables with matches:',len(tabs))
    keep={}
    for t in tabs:
        name=t.ID or t.name; desc=(t.description or '')[:80]
        a=t.to_table()
        cols=[c for c in a.colnames]
        interesting=[c for c in cols if re.search(r'(?i)(sptype|^sp$|spt|class|type|teff|logg|^mass|field|^B$|bfield|var|period|flag|^per|amp|pwd|chi2|mag|^[ugrizyJHKW][0-9]?mag$|fuv|nuv|ruwe|excess|plx|parallax)',c)]
        row={c:str(a[0][c]) for c in interesting[:40]} if len(a) else {}
        keep[name]={'desc':desc,'nrows':len(a),'cols':row}
    json.dump(keep,open(os.path.join(OUT,'allcat_summary.json'),'w'),indent=1)
    for k,v in keep.items():
        s=", ".join(f"{c}={x}" for c,x in list(v['cols'].items())[:14])
        print(f"- {k} [{v['desc']}] n={v['nrows']}: {s[:400]}")
