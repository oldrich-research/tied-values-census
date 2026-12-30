from common import *
from collections import defaultdict
from scipy.stats import wilcoxon
R=rd('../work/r8_rows2.tsv'); L=defaultdict(list)
for r in R: L[(r['nuc'],r['Elev'],r['J'])].append(r)
def go(cls,new,T0=5e-15,T1=1e-12):
    o=[]
    for k,v in L.items():
        f=lambda q:([x for x in q if x['cls']==cls],[x for x in q if x['cls']!=cls])
        old=[x for x in v if x['late']=='0']; a0,b0=f(old)
        b0=[x for x in b0 if not any(abs(float(x['T'])/float(y['T'])-1)<1e-6 for y in a0)]
        used=bool(a0 and b0)
        if new and used: continue
        a,b=f(v); b=[x for x in b if not any(abs(float(x['T'])/float(y['T'])-1)<1e-6 for y in a)]
        if not a or not b: continue
        w=lambda q: wmean([np.log(float(x['T'])) for x in q],[(float(x['rel'])**2+.05**2)**.5 for x in q])
        ma,mb=w(a),w(b); T=np.exp((ma[0]+mb[0])/2)
        if T0<=T<T1 and abs(ma[0]-mb[0])<4: o.append((ma[0]-mb[0],k))
    d=np.array([x[0] for x in o]); g=defaultdict(list); [g[x[1][0]].append(x[0]) for x in o]; m=np.array([np.median(z) for z in g.values()])
    print(f"{cls:6s} {'NEW' if new else 'all'} n={len(d)} median {np.median(d):+.3f} short {(d<0).sum()}/{len(d)} wilcoxon one-sided {wilcoxon(d,alternative='less').pvalue:.2g} | nuclides {len(m)} short {(m<0).sum()} median {np.median(m):+.3f}"); return o
o=go('CAP-P',True)
for c in('LT-A','NNG','LT-P','HI'): go(c,True)
go('CAP-P',False)
print(sorted({x[1][0] for x in o}))
