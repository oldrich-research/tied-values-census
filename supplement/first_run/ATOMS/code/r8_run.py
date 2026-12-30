import sys
from common import *
from collections import defaultdict
H=sys.argv[1] if len(sys.argv)>1 else 'A'
R=[r for r in rd('../work/r8_rows.tsv') if H=='AB' or half(r['nuc'])==H]
M={'LT-P':'LT','LT-D':'LT','LT-T':'LT','LT-3HE':'LT','LT-A':'LTa','CAP-P':'CAPp','CAP-A':'CAPp','CAP-N':'CAPn','LT-N':'NNG'}
L=defaultdict(list)
for r in R: r['c']=M.get(r['cls'],r['cls']); L[(r['nuc'],r['Elev'])].append(r)
P=defaultdict(list);allp=[]
for k,v in L.items():
    for i in range(len(v)):
        for j in range(i+1,len(v)):
            a,b=v[i],v[j]
            if a['ds']==b['ds']: continue
            if a['c']>b['c']: a,b=b,a
            d=np.log(float(a['T'])/float(b['T'])); s=(float(a['rel'])**2+float(b['rel'])**2+.02**2*2)**.5
            if abs(d)<1e-6: continue   # identical value = copied
            P[(a['c'],b['c'])].append((d,s,k,a,b)); allp.append((d,s,k,a,b))
print('half',H,'levels',len({x[2] for x in allp}),'pairs',len(allp))
summary('all',[x[0] for x in allp],[x[0]/x[1] for x in allp])
for k,v in sorted(P.items(),key=lambda t:-len(t[1])):
    if len(v)<15: continue
    d=[x[0] for x in v]; p=[x[0]/x[1] for x in v]
    summary(k[0]+' / '+k[1],d,p); m=wmean([min(max(x[0],-1),1) for x in v],[(x[1]**2+.1**2)**.5 for x in v]); print('       sign +%d/%d p=%.2g'%sign_p(d),' wmean %+.3f +- %.3f'%m[:2],' by time: ',end='')
    for lo,hi,n in((0,1e-13,'<0.1ps'),(1e-13,1e-12,'.1-1ps'),(1e-12,1e-10,'1-100ps'),(1e-10,1e9,'>100ps')):
        q=[x[0] for x in v if lo<=float(x[3]['T'])<hi]
        if len(q)>=8: print(n,len(q),'%+.3f'%np.median(q),'p=%.2g'%sign_p(q)[2],end='; ')
    print()
