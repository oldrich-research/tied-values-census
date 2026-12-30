from common import *
from collections import defaultdict
R=rd('../work/r8_rows.tsv'); L=defaultdict(list)
for r in R: L[(r['nuc'],r['Elev'],r['J'])].append(r)
res=[]
P=[]
for k,v in L.items():
    for i in range(len(v)):
        for j in range(i+1,len(v)):
            if v[i]['ds']!=v[j]['ds']:
                d=np.log(float(v[i]['T'])/float(v[j]['T'])); s=(float(v[i]['rel'])**2+float(v[j]['rel'])**2+.0008)**.5
                if abs(d)>1e-6: P.append((d,s))
p=np.array([a/b for a,b in P]);d=np.array([a for a,b in P]);q=np.percentile(p,[16,84]);sc=max(1,(q[1]-q[0])/2);S=1.4826*np.median(abs(d-np.median(d))); print('scale',sc,'S',S,'pairs',len(P))
for k,v in L.items():
    worst=None
    for i in range(len(v)):
        for j in range(i+1,len(v)):
            if v[i]['ds']==v[j]['ds']: continue
            d=np.log(float(v[i]['T'])/float(v[j]['T'])); s=(float(v[i]['rel'])**2+float(v[j]['rel'])**2+.0008)**.5
            if abs(d)/s/sc>=4 and abs(d)>=3*S and (worst is None or abs(d)/s>worst[0]): worst=(abs(d)/s,d,v[i],v[j])
    if worst: res.append((worst[0],k,worst,v))
res.sort(key=lambda t:-t[0]); print('failing levels',len(res),'with a third set',sum(len({x['ds'] for x in r[3]})>2 for r in res))
f=lambda t: '%.3g'%float(t)
with open('../work/r8_fail.tsv','w') as g:
    g.write('nuc\tElev\tJ\tsets\n')
    for pl,k,w,v in res: g.write('\t'.join(k)+'\t'+'; '.join(f"{x['id'][:40]}={f(x['T'])}s±{100*float(x['rel']):.0f}%" for x in v)+'\n')
for pl,k,w,v in res[:70]: print('%.1f'%pl,k,'factor %.2f'%np.exp(abs(w[1])),' | '.join(f"{x['cls']}:{x['id'][:26]}={f(x['T'])}±{100*float(x['rel']):.0f}%" for x in v)[:420])
