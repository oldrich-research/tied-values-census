import pickle,sys
from common import *
from collections import defaultdict
P=pickle.load(open('../work/r9_pairs.pkl','rb')); H=sys.argv[1]
o=[]
for nuc,l,x,y in P:
    if H!='AB' and half(nuc)!=H: continue
    k={'EC':'DEC','B-':'DEC','IT':'DEC','A':'DEC','NG':'NG','NGR':'NG','BEAM':'BEAM'}
    a,b=(x,y) if k[x[2]]<=k[y[2]] else (y,x)
    o.append((a[0]-b[0],(a[1]**2+b[1]**2)**.5,(a[0]+b[0])/2,k[a[2]]+'-'+k[b[2]],nuc,l,a,b))
print('half',H); summary('all (keV)',[t[0] for t in o],[t[0]/t[1] for t in o])
C=defaultdict(list)
for t in o: C[t[3]].append(t)
for c,v in sorted(C.items()):
    summary(c,[t[0] for t in v],[t[0]/t[1] for t in v])
    for lo,hi in((0,150),(150,400),(400,800),(800,1300),(1300,2000),(2000,3000),(3000,5000),(5000,12000)):
        q=[t for t in v if lo<=t[2]<hi]
        if len(q)>=25:
            d=np.array([t[0] for t in q]);s=np.array([t[1] for t in q]); w=wmean(np.clip(d,-1,1),(s**2+.03**2)**.5); print(f'     {lo}-{hi} n={len(q)} median {1000*np.median(d):+.1f} eV  wmean {1000*w[0]:+.1f}±{1000*w[1]:.1f} eV  sign',sign_p(d)[0],'/',sign_p(d)[1],'p=%.2g'%sign_p(d)[2],' ppm %+.0f'%(1e6*np.median(d/np.array([t[2] for t in q]))))
