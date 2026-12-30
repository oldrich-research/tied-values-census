import sys; sys.path.insert(0,'code')
from lib import half
import numpy as np,pickle,collections,re
mad=lambda x:1.4826*np.median(abs(np.asarray(x)-np.median(x)))
R=[r for r in pickle.load(open('data/c1_rows.pkl','rb')) if 'err' not in r]; h=sys.argv[1]
R=[r for r in R if h=='AB' or half(r['f'])==h]
def cls(r): return r['f'].split('/')[0]
def show(l,x):
    if not x: return
    m=np.array([r['mx'] for r in x]); q=np.array([r['rms'] for r in x]); print('%-34s n=%4d median max|dn| %.5f rms %.5f  median rel %.4f relrms %.4f share >0.001 %.2f >0.01 %.2f >0.03 %.2f >0.1 %.2f'%(l,len(x),np.median(m),np.median(q),np.median([r['rel'] for r in x]),np.median([r['relrms'] for r in x]),np.mean(m>1e-3),np.mean(m>1e-2),np.mean(m>.03),np.mean(m>.1)))
show('all',R)
for t in sorted({r['typ'] for r in R}): show('type '+t,[r for r in R if r['typ']==t])
show('no k given',[r for r in R if not r['hask']]); show('k given, max k<1e-3',[r for r in R if r['hask'] and r['kmax']<1e-3]); show('k absorbing',[r for r in R if r['kmax']>=1e-3])
for s in sorted({cls(r) for r in R}): show('shelf '+s,[r for r in R if cls(r)==s])
K=[r for r in R if r['kmax']>=1e-3]; q=np.array([r['relrms'] for r in K]); print('absorbing sets: relrms quantiles',np.percentile(q,[10,25,50,75,90,95]).round(4),'fail rel>=0.03 & >4se:',sum(r['rel']>=.03 and r['mx']>4*r['se'] for r in K),'of',len(K))
T=[r for r in R if r['kmax']<1e-3]; print('transparent sets: fail >=0.01 & >4se',sum(r['mx']>=.01 and r['mx']>4*r['se'] for r in T),'of',len(T))
if len(sys.argv)>2:
    k=int(sys.argv[2])
    for lab,x in (('NO K',[r for r in R if r['kmax']<1e-3]),('WITH K',[r for r in R if r['kmax']>=1e-3])):
        print('---',lab)
        for r in sorted(x,key=lambda r:-(r['rel'] if lab=='WITH K' else r['mx']))[:k]: print('%-58s %s n%d %.3g-%.3gum n~%.2f max %+.3f at %.3g rel %.3f se %.4f kmax %.2g | %s'%(r['f'][:58],r['typ'],r['n'],r['lmin'],r['lmax'],r['nmed'],r['dnj'],r['lj'],r['rel'],r['se'],r['kmax'],(r['ref'][:70]).replace('\n',' ')))
