from common import *
import re,pickle
from collections import defaultdict
R=rd('../work/ame.tsv'); out=[]
F=lambda x: float(x) if x not in('','None') else None
for r in R:
    if r['vi'] in('','None') or r['adj'] in('','None') or r['est']=='True': continue
    if r['Dg'] in('o','D','R','2','3','4','5') : continue
    v,s,a,sa=F(r['v']),F(r['s']),F(r['adj']),F(r['sadj']); f=F(r['F']) or 1.0
    vi=F(r['vi'])
    s=s*f
    if s<=0: continue
    if r['Dg'] in('1','–','-','−') or re.match(r'\d',r['Dg']):
        q=s*s-sa*sa
        if q<=0.02*s*s: continue
        sg=q**.5; used=1
    else: sg=(s*s+sa*sa)**.5; used=0
    d=v-a
    # AME prints vi=(adj-input)/sigma : check of parse
    if abs(-(d)/s-vi)>0.35+0.05*abs(vi)+0.06/s*0: 
        chk=0
    else: chk=1
    yr=re.match(r'(\d\d)',r['ref']); y=int(yr.group(1)) if yr else None; y=(1900+y if y>25 else 2000+y) if y is not None else None
    out.append(dict(item=r['item'],cls=r['cls'],d=d,sig=sg,pull=d/sg,used=used,chk=chk,yr=y,lab=r['lab'],Dg=r['Dg'],ref=r['ref'],Q=v,s=s,a=a,sa=sa,half=half(r['item'])))
print(len(out),'parse check ok',sum(x['chk'] for x in out)); out=[x for x in out if x['chk']]
pickle.dump(out,open('../work/r7_out.pkl','wb'))
summary('all',[x['d'] for x in out],[x['pull'] for x in out])
C=defaultdict(list)
for x in out: C[x['cls']].append(x)
for k,o in sorted(C.items(),key=lambda t:-len(t[1])):
    if len(o)>=20: summary(k,[x['d'] for x in o],[x['pull'] for x in o]); print('        sign test +%d of %d p=%.2g'%sign_p([x['d'] for x in o]))
