from common import *
import re,pickle
from collections import defaultdict
R=rd('../work/alpha.tsv'); D=defaultdict(list)
DER=re.compile(r'from (the )?(e\(?level|level|q)|q\(\|a\)|calculat|deduc|from \|g|not observed|obscured|doublet|unresolved|assum|estimat|theor|by coin|from scheme',re.I)
nd=0
for r in R:
    com=r['com']; segE=' '.join(s for s in re.split(r'(?=\b(?:E|IA|HF|E,IA)\$)',com) if not s.startswith(('IA$','HF$')))
    if DER.search(segE) or r['q'] in('?','S'): nd+=1; continue
    if re.search(r'E(\([^)]*\))?\$[^$]*(from Q|obtained from Q|calculated|from \|g|E\(level\) values)',r['gen']): r['genbad']=1
    D[r['ds']].append(r)
out=[]
for k,L in D.items():
    if len(L)<2: continue
    for r in L:
        A=int(r['Ap']); f=A/(A-4.0); r['qq']=float(r['Ea'])*f*(1+0) ; r['f']=f
        # exact: Q=Ea*(M_parent)/(M_parent-M_alpha) with M in u ~ A
        r['Q']=float(r['Ea'])*(A/(A-4.0026)); r['sa']=float(r['dEa'])*f; r['I']=float(r['IA']) if r['IA'] not in('','None') else 0
    ref=max(L,key=lambda r:(r['I']+1e-9)/r['sa'])
    for r in L:
        if r is ref: continue
        d=(r['Q']+float(r['EL']))-(ref['Q']+float(ref['EL'])); se=[float(x) if x not in('None','') else 1.0 for x in(r['dEL'],ref['dEL'])]
        s=(r['sa']**2+ref['sa']**2+se[0]**2+se[1]**2)**.5
        out.append(dict(nuc=r['nuc'],id=r['id'],EL=float(r['EL']),Ea=float(r['Ea']),dEa=float(r['dEa']),I=r['I'],refE=float(ref['EL']),Eref=float(ref['Ea']),dEref=float(ref['dEa']),d=d,sig=s,pull=d/s,half=half(r['nuc']+r['id']),gb=r.get('genbad',0),HF=r['HF'],com=r['com'][:160],ref=r['ref'],J=r['J']))
print('dropped by note',nd,'decays',len({(x['nuc'],x['id']) for x in out}))
g=[x for x in out if not x['gb']]
s,S=summary('alpha all',[x['d'] for x in g],[x['pull'] for x in g]); summary('  (general note derived)',[x['d'] for x in out if x['gb']],[x['pull'] for x in out if x['gb']])
print('|d|<0.05:',np.mean([abs(x['d'])<.05 for x in g]))
pickle.dump(out,open('../work/r3_out.pkl','wb'))
fl=[x for x in g if abs(x['pull'])/s>=4 and abs(x['d'])>=3*S]
print(len(fl)); 
for x in sorted(fl,key=lambda x:-abs(x['pull']))[:45]: print(x['nuc'],x['id'][:28],'EL=%.1f (%s) Ea=%.1f(%.1f) I=%.3g | ref EL=%.1f Ea=%.1f(%.1f) | d=%+.1f pull=%+.1f'%(x['EL'],x['J'],x['Ea'],x['dEa'],x['I'],x['refE'],x['Eref'],x['dEref'],x['d'],x['pull']),x['com'][:90])
