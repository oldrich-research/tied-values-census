import sys
from common import *
from collections import defaultdict
import pickle
R=rd('../work/r8_rows.tsv'); ds=pickle.load(open('../work/ensdf.pkl','rb'))
for a in sys.argv[1:]:
    nuc,key=a.split(':',1); L=defaultdict(list)
    for r in R:
        if r['nuc']==nuc: L[r['Elev']].append(r)
    sets={int(r['ds']):r for r in R if r['nuc']==nuc and key in r['id']}
    for n in sets:
        d=ds[n]; print('=====',nuc,d['id'],d['ref'],d['date'])
        for rt,c,t in d['com']:
            if 'half' in t.lower() or 'mean li' in t.lower() or '|t' in t or 'T$' in t or 'T1/2' in t.upper() or 'T(' in t: print('   #',t.strip()[:260])
        for e,v in L.items():
            m=[x for x in v if int(x['ds'])==n]
            if m and len(v)>1: print('   %-9s'%e,'%.4g±%.0f%%'%(float(m[0]['T']),100*float(m[0]['rel'])),'| others:',' ; '.join(f"{x['id'][:22]} {float(x['T']):.4g}±{100*float(x['rel']):.0f}% [{float(m[0]['T'])/float(x['T']):.2f}]" for x in v if int(x['ds'])!=n),'|',m[0]['com'][:80])
