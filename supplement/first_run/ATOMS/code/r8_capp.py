from common import *
from collections import defaultdict
from scipy.stats import wilcoxon
import re
R=rd('../work/r8_rows.tsv'); 
def go(cls,T0,T1,H,show=False):
    L=defaultdict(list)
    for r in R:
        if H=='AB' or half(r['nuc'])==H: L[(r['nuc'],r['Elev'],r['J'])].append(r)
    o=[]
    for k,v in L.items():
        a=[x for x in v if x['cls']==cls]; b=[x for x in v if x['cls']!=cls and not any(abs(float(x['T'])/float(y['T'])-1)<1e-6 for y in v if y['cls']==cls)]
        if not a or not b: continue
        ma=wmean([np.log(float(x['T'])) for x in a],[(float(x['rel'])**2+.05**2)**.5 for x in a]);mb=wmean([np.log(float(x['T'])) for x in b],[(float(x['rel'])**2+.05**2)**.5 for x in b])
        T=np.exp((ma[0]+mb[0])/2)
        if T0<=T<T1 and abs(ma[0]-mb[0])<4: o.append((ma[0]-mb[0],(ma[1]**2+mb[1]**2)**.5,k,T,[x['id'] for x in a],len(b)))
    d=np.array([x[0] for x in o]); 
    print(f'{cls:6s} {T0:.0e}-{T1:.0e} half {H}: n={len(d)} nuclides {len({x[2][0] for x in o})} median {np.median(d):+.3f} mean {np.mean(np.clip(d,-2,2)):+.3f} sign +{(d>0).sum()}/{len(d)} p={sign_p(d)[2]:.2g} wilcoxon {wilcoxon(d).pvalue:.2g}') if len(d)>6 else None
    if show:
        t=defaultdict(list)
        for x in o: t[(x[2][0],x[4][0][:16])].append(x[0])
        for k,v in sorted(t.items(),key=lambda t:-len(t[1])): 
            if len(v)>=3: print('    ',k,len(v),'median %+.2f'%np.median(v),[round(z,2) for z in v])
    return o
for c in('CAP-P','LT-A','LT-P','LT-D','LT-3HE','NNG','NRF','HI','DECAY','CAP-N','COUL','EE'):
    for H in 'AB': go(c,0,1e-12,H)
go('CAP-P',0,1e-12,'AB',True)
