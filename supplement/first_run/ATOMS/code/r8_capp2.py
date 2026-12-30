from common import *
from collections import defaultdict
from scipy.stats import wilcoxon
import re
R=[r for r in rd('../work/r8_rows.tsv')]
L=defaultdict(list)
for r in R: L[(r['nuc'],r['Elev'],r['J'])].append(r)
def pairs(A,B,T0=0,T1=1e-12,f=lambda k,a:True):
    o=[]
    for k,v in L.items():
        a=[x for x in v if x['cls'] in A]; b=[x for x in v if x['cls'] in B and not any(abs(float(x['T'])/float(y['T'])-1)<1e-6 for y in v if y['cls'] in A)]
        if not a or not b or not f(k,a): continue
        w=lambda q: wmean([np.log(float(x['T'])) for x in q],[(float(x['rel'])**2+.05**2)**.5 for x in q])
        ma,mb=w(a),w(b); T=np.exp((ma[0]+mb[0])/2)
        if T0<=T<T1 and abs(ma[0]-mb[0])<4: o.append((ma[0]-mb[0],(ma[1]**2+mb[1]**2)**.5,k,T))
    return o
def rep(n,o):
    if len(o)<5: print(f'{n:44s} n={len(o)}'); return
    d=np.array([x[0] for x in o]); g=defaultdict(list)
    for x in o: g[x[2][0]].append(x[0])
    m=np.array([np.median(v) for v in g.values()]); s=np.array([x[1] for x in o]); w=wmean(np.clip(d,-1,1),(s**2+.15**2)**.5)
    print(f'{n:44s} n={len(d):3d} median {np.median(d):+.3f} wmean {w[0]:+.3f}±{w[1]:.3f} levels short {(d<0).sum()}/{len(d)} wilcoxon {wilcoxon(d).pvalue:.2g} | nuclides {len(m)} median {np.median(m):+.3f} short {(m<0).sum()} p={sign_p(m)[2]:.2g} wilcoxon {wilcoxon(m).pvalue:.2g}' if len(m)>4 else f'{n:44s} n={len(d):3d} median {np.median(d):+.3f} wmean {w[0]:+.3f}±{w[1]:.3f} short {(d<0).sum()}/{len(d)}')
C=('CAP-P',); allc={r['cls'] for r in R}
rep('(p,g) vs all, T<1ps',pairs(C,allc-{'CAP-P'}))
rep('(p,g) vs feeding-free NRF+EE+COUL',pairs(C,{'NRF','EE','COUL'}))
rep('(p,g) vs beta decay (Doppler broadening)',pairs(C,{'DECAY'}))
for c in('LT-P','LT-A','LT-D','LT-3HE','NNG','HI','CAP-N'): rep('(p,g) vs '+c,pairs(C,{c}))
print('--- others against the feeding-free methods')
for c in('LT-P','LT-A','LT-D','LT-3HE','NNG','HI','CAP-N','DECAY'): rep(c+' vs NRF+EE+COUL',pairs({c},{'NRF','EE','COUL'}))
print('--- (p,g) vs all by lifetime')
for a,b in((0,5e-15),(5e-15,2e-14),(2e-14,6e-14),(6e-14,2e-13),(2e-13,1e-12),(1e-12,1e-11)): rep(f'   {a:.0e}-{b:.0e}',pairs(C,allc-{'CAP-P'},a,b))
A=lambda k:int(re.match(r'\d+',k[0]).group())
for a,b in((1,21),(21,30),(30,40),(40,60),(60,100)): rep(f'   A {a}-{b}',pairs(C,allc-{'CAP-P'},f=lambda k,x:a<=A(k)<b))
rep('   without all sets of 24Mg 32S 35Cl',pairs(C,allc-{'CAP-P'},f=lambda k,x:k[0] not in('24MG','32S','35CL')))
import random
o=pairs(C,allc-{'CAP-P'}); nu=sorted({x[2][0] for x in o}); by=defaultdict(list)
for x in o: by[x[2][0]].append(x[0])
random.seed(1); b=[np.median([z for n in random.choices(nu,k=len(nu)) for z in by[n]]) for _ in range(4000)]; print('cluster bootstrap over nuclides: median %.3f, 95%% %.3f..%.3f, P(>0)=%.4f'%(np.median(b),*np.percentile(b,[2.5,97.5]),np.mean(np.array(b)>=0)))
