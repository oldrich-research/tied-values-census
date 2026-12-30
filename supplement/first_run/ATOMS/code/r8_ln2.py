"""Search ENSDF data sets for a common lifetime offset of ln2 (mean life written as half-life or converted twice)."""
from common import *
from collections import defaultdict
R=rd('../work/r8_rows.tsv'); L=defaultdict(list); 
for r in R: r['t']=np.log(float(r['T'])); r['s']=(float(r['rel'])**2+.03**2)**.5; L[(r['nuc'],r['Elev'],r['J'])].append(r)
P=[]
for k,v in L.items():
    for i in range(len(v)):
        for j in range(len(v)):
            if v[i]['ds']!=v[j]['ds'] and abs(v[i]['t']-v[j]['t'])>1e-6: P.append((v[i]['t']-v[j]['t'],(v[i]['s']**2+v[j]['s']**2)**.5,v[i],v[j],k))
# histogram of |d| for precise pairs
a=np.array([abs(p[0]) for p in P if p[1]<.12 and p[2]['ds']<p[3]['ds']]); h,e=np.histogram(a,np.arange(0,1.01,.0525)); print('precise pairs',len(a)); print(' '.join(f'{x:.2f}:{n}' for x,n in zip(e,h)))
# per data set offset against all others
D=defaultdict(list)
for d,s,x,y,k in P: D[x['ds']].append((d,s,k,y))
rows=[]
for ds,v in D.items():
    lv=defaultdict(list)
    for d,s,k,y in v: lv[k].append((d,s))
    if len(lv)<4: continue
    q=[wmean([z[0] for z in t],[z[1] for z in t])[:2] for t in lv.values()]
    d=np.array([z[0] for z in q]);s=np.array([(z[1]**2+.08**2)**.5 for z in q])
    med=np.median(d); 
    # likelihood: offset 0 vs +-ln2, robust (mixture with wide gaussian)
    def ll(m): return np.log(.8*np.exp(-.5*((d-m)/s)**2)/s+.2*np.exp(-.5*((d-m)/1.0)**2)/1.0).sum()
    l0=ll(0);lp=ll(.3665);lm=ll(-.3665); grid=np.linspace(-1,1,201); best=grid[np.argmax([ll(g) for g in grid])]
    x=[r for r in R if r['ds']==ds][0]
    rows.append((max(lp,lm)-l0,x['nuc'],x['id'],len(d),med,best,lp-l0,lm-l0,ll(best)-l0,x['ref'],x['date']))
rows.sort(key=lambda r:-r[0]); print('sets with >=4 common levels',len(rows))
for r in rows[:30]: print('dlnL(+ln2|-ln2)=%.1f/%.1f  best %+.2f (dlnL %.1f) med %+.2f n=%d  %s  %s  %s %s'%(r[6],r[7],r[5],r[8],r[4],r[3],r[1],r[2][:44],r[9][:24],r[10]))
b=np.array([r[5] for r in rows if r[8]>2]); print('best offsets of sets that prefer an offset (dlnL>2):',np.round(np.sort(b),2))
