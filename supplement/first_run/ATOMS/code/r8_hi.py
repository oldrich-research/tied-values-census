"""Heavy-ion in-beam lifetimes against all other classes, one number per level (0.1 ps < T < 100 ps)."""
import sys
from common import *
from collections import defaultdict
from scipy.stats import wilcoxon
H=sys.argv[1]; verbose=len(sys.argv)>2
R=[r for r in rd('../work/r8_rows.tsv') if H=='AB' or half(r['nuc'])==H]
L=defaultdict(list)
for r in R: L[(r['nuc'],r['Elev'],r['J'])].append(r)
def run(T0,T1,excl=(),label='',jf=None,hi=lambda r:r['cls']=='HI'):
    out=[]
    for k,v in L.items():
        if jf and not jf(k): continue
        a=[x for x in v if hi(x)]; b=[x for x in v if not hi(x) and x['cls'] not in excl]
        if not a or not b: continue
        # drop copied values
        a=[x for x in a if not any(abs(float(x['T'])/float(y['T'])-1)<1e-6 for y in b)]
        if not a: continue
        ma=wmean([np.log(float(x['T'])) for x in a],[(float(x['rel'])**2+.05**2)**.5 for x in a]); mb=wmean([np.log(float(x['T'])) for x in b],[(float(x['rel'])**2+.05**2)**.5 for x in b])
        T=np.exp((ma[0]+mb[0])/2)
        if not T0<=T<T1: continue
        out.append((ma[0]-mb[0],(ma[1]**2+mb[1]**2)**.5,k,T,[x['cls'] for x in b],len(a),len(b)))
    if len(out)<6: return out
    d=np.array([o[0] for o in out]);s=np.array([o[1] for o in out]); w=wmean(np.clip(d,-1,1),(s**2+.1**2)**.5)
    print(f'{label:30s} n={len(d):4d} median {np.median(d):+.3f} mean(w) {w[0]:+.3f}±{w[1]:.3f} sign +{(d>0).sum()}/{len(d)} p={sign_p(d)[2]:.2g} wilcoxon p={wilcoxon(d).pvalue:.2g}')
    return out
print('HALF',H)
o=run(1e-13,1e-10,label='HI vs all, 0.1-100 ps')
run(1e-13,1e-12,label='   0.1-1 ps');run(1e-12,1e-11,label='   1-10 ps');run(1e-11,1e-10,label='   10-100 ps');run(1e-10,1,label='   control >100 ps');run(0,1e-13,label='   <0.1 ps')
for c in('DECAY','COUL','LT-A','LT-P','NNG','CAP-P'):
    run(1e-13,1e-10,excl=tuple(x for x in('DECAY','COUL','LT-A','LT-P','LT-D','LT-T','LT-3HE','NNG','CAP-P','CAP-A','CAP-N','NRF','EE','OTHER','LT-N') if x!=c),label='   against '+c)
yr=lambda k: None
import re
def J(k):
    m=re.search(r'(\d+)(/2)?',k[2]); return (int(m.group(1))/(2 if m.group(2) else 1)) if m else None
run(1e-13,1e-10,label='   J<=3',jf=lambda k:J(k) is not None and J(k)<=3);run(1e-13,1e-10,label='   J>3',jf=lambda k:J(k) is not None and J(k)>3)
A=lambda k:int(re.match(r'\d+',k[0]).group())
run(1e-13,1e-10,label='   A<=70',jf=lambda k:A(k)<=70);run(1e-13,1e-10,label='   A>70',jf=lambda k:A(k)>70)
if verbose:
    for x in sorted(o,key=lambda x:-abs(x[0]/x[1]))[:25]: print(x[2],'d=%+.2f±%.2f T=%.3g'%(x[0],x[1],x[3]),x[4])
