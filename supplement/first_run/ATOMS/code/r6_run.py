"""R6 coupling x BR products"""
from common import *
import re,pickle
from collections import defaultdict
R=rd('../work/pdg_rows.tsv'); D=defaultdict(lambda:{'P':[],'B':[]})
bad=re.compile(r'divid|reports \[|reports G|calculat|deriv|Recalculated|using.*G\(.*e\+ e-|using the value of G|obtained from|not independent|superseded|same experimental measurement',re.I)
for r in R:
    k=(r['parent'],r['key'],r['coup'],r['f'])
    if r['parent'] in('B+','B0'): continue
    if bad.search(r['foot']) and not (r['side']=='P' and not re.search('superseded',r['foot'],re.I)): continue
    U={'eV':1.,'keV':1e3,'MeV':1e6,'GeV':1e9,'meV':1e-3}; u=U.get(r['unit'],1.) if r['side']=='P' else 1.
    v=float(r['v'])*u; e=u*(float(r['ep'])+float(r['em']))/2
    if v<=0 or e/v>.7: continue
    D[k][r['side']].append((v,(e*e+(0.01*v)**2)**.5,r['ref'],r['foot'][:120],r['unit'],r['yr']))
G=defaultdict(list)
for k,s in D.items():
    refsP={x[2] for x in s['P']}; B=[x for x in s['B'] if x[2] not in refsP]
    if not s['P'] or not B: continue
    p=wmean([x[0] for x in s['P']],[x[1] for x in s['P']]); b=wmean([x[0] for x in B],[x[1] for x in B])
    x=np.log(p[0]/b[0]); e=((p[1]/p[0])**2+(b[1]/b[0])**2)**.5
    G[k[:3]].append(dict(parent=k[0],key=k[1],coup=k[2],f=k[3],x=x,e=e,P=p[0],sP=p[1],B=b[0],sB=b[1],nP=len(s['P']),nB=len(B),refP=[z[2] for z in s['P']],refB=[z[2] for z in B]))
allx=[]
for k,L in sorted(G.items(),key=lambda t:-len(t[1])):
    if len(L)<3: continue
    m,e,b=wmean([x['x'] for x in L],[x['e'] for x in L])
    print(k,'n=',len(L),'Gamma_X=%.4g (+-%.1f%%) birge %.2f'%(np.exp(m),100*e,b))
    for x in L:
        o=[y for y in L if y is not x]; mm,ee,bb=wmean([y['x'] for y in o],[y['e'] for y in o])
        x['d']=x['x']-mm; x['sig']=(x['e']**2+ee**2)**.5; x['pull']=x['d']/x['sig']; allx.append(x)
    for x in sorted(L,key=lambda x:-abs(x['pull'])): print('    %-42s ratio %.3f pull %+.1f  P=%.4g(%.2g) %s | B=%.4g(%.2g) %s'%(x['f'][:42],np.exp(x['d']),x['pull'],x['P'],x['sP'],x['refP'],x['B'],x['sB'],x['refB']))
summary('all parents',[x['d'] for x in allx],[x['pull'] for x in allx])
pickle.dump(allx,open('../work/r6_out.pkl','wb'))
