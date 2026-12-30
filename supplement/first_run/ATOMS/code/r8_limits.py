import re,pickle,numpy as np
from collections import defaultdict
from common import *
from ensdf import num
R=[r for r in rd('../work/r8_rows.tsv')]; L=defaultdict(list)
for r in R: L[(r['nuc'],r['Elev'],r['J'])].append(r)
print('--- (p,g) against feeding-free strengths')
for k,v in L.items():
    a=[x for x in v if x['cls']=='CAP-P']; b=[x for x in v if x['cls'] in('NRF','EE','COUL')]
    if a and b and float(a[0]['T'])<1.5e-12:
        w=lambda q: wmean([np.log(float(x['T'])) for x in q],[(float(x['rel'])**2+.05**2)**.5 for x in q]); d=w(a)[0]-w(b)[0]
        if abs(d)>1e-6: print(k,'(p,g) %s ±%s%%'%(a[0]['T'],round(100*float(a[0]['rel']))),'| '+' ; '.join(f"{x['cls']} {float(x['T']):.3g}±{100*float(x['rel']):.0f}%" for x in b),'| ln %+.2f'%d,'| all others: '+' '.join(f"{x['cls']}:{float(x['T']):.3g}" for x in v if x['cls'] not in('CAP-P','NRF','EE','COUL')))
# limits
exec(open('r8_build.py').read().split("rows=[];cc=Counter()")[0].replace("pickle.load(open('../work/ensdf.pkl','rb'))","pickle.load(open('../work/ensdf.pkl','rb'))"))
AD={}
for nuc,l in by.items():
    ad=[d for _,k,d in l if k=='ADOPTED' and d['levels']]
    if ad: ad=max(ad,key=lambda d:len(d['levels'])); AD[nuc]=[(x['E'],x['Es'],x['J']) for x in ad['levels'] if x['E'] is not None and not re.search('[A-Z]',x['Es'])]
cnt=defaultdict(lambda:[0,0,0,0]); ex=[]
for nuc,l in by.items():
    if nuc not in AD: continue
    for n,k,d in l:
        if k=='ADOPTED': continue
        for x in d['levels']:
            m=re.match(r'^([\d.E+-]+)\s*([A-Z]+)$',x['T'].strip()); q=x['dT'].strip()[:2]
            if not m or q not in('LT','LE','GT','GE') or x['E'] is None or m.group(2) not in U: continue
            t=float(m.group(1))*U[m.group(2)]; near=sorted((abs(e-x['E']),es,j) for e,es,j in AD[nuc])[:2]
            if near[0][0]>1.5 or (len(near)>1 and near[1][0]<max(1,2*near[0][0])): continue
            o=[r for r in L.get((nuc,near[0][1],near[0][2]),[]) if r['cls']!=k]
            if not o or t>1e-12: continue
            w=wmean([np.log(float(r['T'])) for r in o],[(float(r['rel'])**2+.05**2)**.5 for r in o]); z=(np.log(t)-w[0])/w[1]
            c=cnt[k]
            if q in('LT','LE'): c[0]+=1; c[1]+= z<-1.5
            else: c[2]+=1; c[3]+= z>1.5
            if k=='CAP-P' and ((q in('LT','LE') and z<-1.5) or (q in('GT','GE') and z>1.5)): ex.append((nuc,near[0][1],q,t,np.exp(w[0]),round(z,1)))
print('class: upper limits, broken (too short); lower limits, broken (too long)')
for k,c in sorted(cnt.items(),key=lambda t:-t[1][0]): print(k,c)
print(ex)
