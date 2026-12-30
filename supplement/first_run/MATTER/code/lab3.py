"""P1 on new objects (ILThermo papers not in ThermoML or >=2020): within one paper/laboratory, is delta the same for different liquids?"""
import sys; sys.path.insert(0,'code')
from lib import *
rows=[r for r in pickle.load(open('data/ilt_rows.pkl','rb')) if r['ekT']<0.03]
import e1_sum
seen={(re.sub(r'[^a-z]','',r['auth_r'].split('[')[0].split(',')[0].lower()),r['year_r'],r['name'].lower()) for r in e1_sum.rows}
def new(r):
    a=re.sub(r'[^a-z]','',r['auth_r'].split(' et al')[0].split(' and ')[0].split(' (')[0].lower())
    return not any(s[0][-6:]==a[-6:] and abs(int(s[1] or 0)-r['yr_r'])<=1 and s[2]==r['name'].lower() for s in seen)
N=[r for r in rows if new(r)]
G=collections.defaultdict(lambda: collections.defaultdict(list))
for r in N: G[r['auth_r'].split(' et al')[0].split(' and ')[0].split(' (')[0]][r['name']].append(r['delta'])
g=[(k,[np.median(x) for x in v.values()]) for k,v in G.items()]; g2=[(k,v) for k,v in g if len(v)>=2 ]
print('new density papers x liquids',sum(len(v) for k,v in g),'laboratories',len(g),'with >=2 liquids',len(g2))
for k,v in sorted(g2,key=lambda z:np.median(z[1])): print('  %-24s n=%2d median %+.4f  values %s'%(k,len(v),np.median(v),' '.join('%+.3f'%x for x in sorted(v))))
V=[np.clip(v,-.12,.12) for k,v in g2]
def F(V):
    a=np.concatenate(V); gm=a.mean(); b=sum(len(v)*(np.mean(v)-gm)**2 for v in V)/(len(V)-1); w=sum(((v-np.mean(v))**2).sum() for v in V)/(len(a)-len(V)); return b/w,np.sqrt(w),np.sqrt(max(0,(b-w)/(len(a)/len(V))))
f=F(V); rng=np.random.default_rng(2); a=np.concatenate(V); ix=np.cumsum([len(v) for v in V])[:-1]; p=np.mean([F(np.split(rng.permutation(a),ix))[0]>=f[0] for i in range(5000)])
print('F %.2f within %.4f between %.4f p=%.4f'%(*f,p))
