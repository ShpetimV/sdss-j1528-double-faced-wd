import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import ROOT, SDSS, ARCH, WORK, RESULTS  # repository layout
import xml.etree.ElementTree as ET, os, json, re
P=os.path.join(WORK, 'vizier', 'allcat_3as.vot')
ns=''
tabs=[]; cur=None
for ev,el in ET.iterparse(P,events=('start','end')):
    tag=el.tag.split('}')[-1]
    if ev=='start' and tag=='TABLE': cur={'name':el.get('name'),'id':el.get('ID'),'fields':[],'rows':[],'desc':''}
    elif ev=='end' and tag=='DESCRIPTION' and cur is not None and not cur['desc']: cur['desc']=(el.text or '').strip()[:90]
    elif ev=='end' and tag=='FIELD' and cur is not None: cur['fields'].append(el.get('name'))
    elif ev=='end' and tag=='TR' and cur is not None:
        cur['rows'].append([ (td.text or '').strip() for td in el if td.tag.split('}')[-1]=='TD']); el.clear()
    elif ev=='end' and tag=='TABLE' and cur is not None: tabs.append(cur); cur=None
print('n tables:',len(tabs))
pat=re.compile(r'(?i)(sptype|^sp$|spt|^class|^type|teff|logg|^mass|bfield|^B$|vari|period|^per$|flag|amp|pwd|chi2|^_r$|^name|wdj|^mag|^[ugrizyJHKW]mag$|^[ugrizyJHKW][0-9]?mag$|fuv|nuv|ruwe|aen|epsi|plx|^Gmag$|W1|W2|^Jmag|^Kmag|^Hmag|^Ymag)')
summ={}
for t in tabs:
    if not t['rows']: continue
    r=t['rows'][0]; d={f:v for f,v in zip(t['fields'],r) if pat.search(f or '') and v not in ('','--')}
    summ[t['name']]={'desc':t['desc'],'n':len(t['rows']),'vals':d}
json.dump(summ,open(os.path.join(os.path.dirname(P),'allcat_summary.json'),'w'),indent=1)
for k,v in summ.items():
    s=", ".join(f"{a}={b}" for a,b in list(v['vals'].items())[:16])
    print(f"- {k} [{v['desc'][:60]}]: {s[:330]}")
