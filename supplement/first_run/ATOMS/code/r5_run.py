"""R5 Kratzer relation"""
from common import *
import re,pickle
from collections import defaultdict,Counter
def num(s):
    """returns value, sigma, bracket flag; None if unusable"""
    s=s.strip()
    if not s: return None
    b='[' in s; p='(' in s.replace('(Z)','').replace('(H)','')
    s=re.sub(r'\b(HQ|H|Z|R|V|VR|S)\b','',s.replace('(Z)','').replace('(H)',''))
    s=s.replace('[','').replace(']','').replace('(','').replace(')','').replace('−','-')
    s=re.sub(r'\s*_\s*(\d*)','_\\1',s).strip()
    m=re.match(r'^([+-]?\d*\.?\d*(?:_\d*)?\d*)(?:E-?_?(-?\d+)|E_-(\d+))?$',s.replace(' ','').replace('E- _','E-'))
    if not m: 
        m=re.match(r'^([+-]?\d*\.?\d*)(?:_(\d+))?E(-?)_?(\d+)$',s.replace(' ',''))
        if not m: return None
        mant,sub,ex=m.group(1),m.group(2) or '',-int(m.group(4))
    else:
        t=m.group(1); mant,sub=(t.split('_')+[''])[:2] if '_' in t else (t,''); ex=int(m.group(2) or 0) if m.group(2) else (-int(m.group(3)) if m.group(3) else 0)
        if m.group(2) and int(m.group(2))>0: ex=-int(m.group(2))
    full=mant+sub
    if not re.match(r'^[+-]?\d*\.?\d+\.?$|^[+-]?\d+\.?$',full): return None
    v=float(full); dec=len(full.split('.')[1]) if '.' in full else 0
    return v*10.0**ex,(3 if sub else 1)*10.0**(ex-dec),b,p
rows=rd('../work/hh_raw.tsv'); out=[];why=Counter()
for r in rows:
    w,B,D,a=num(r['we']),num(r['Be']),num(r['De']),num(r['ae'])
    if not(w and B and D): why['missing/unparsed']+= bool(r['we'] and r['Be'] and r['De']); continue
    if w[3] or B[3] or D[3]: why['uncertain ( )']+=1; continue
    if w[2]: why['we in [ ]']+=1; continue
    b=B[0];sb=B[1]
    if B[2]:
        if not a: why['B0 without ae']+=1; continue
        b+=a[0]/2; sb=(sb**2+(a[1]/2)**2)**.5
    if D[0]<=0 or w[0]<=0 or b<=0: continue
    d=np.log(D[0]*w[0]**2/(4*b**3)); rel=((D[1]/D[0])**2+(2*w[1]/w[0])**2+(3*sb/b)**2)
    corr=100*(b/w[0])**2
    s=(rel+corr**2+.01**2+(.03**2 if D[2] else 0))**.5
    nm=f"{r['iso']}{r['formula']}"
    out.append(dict(mol=r['formula'],iso=r['iso'],name=r['name'],id=r['id'],state=r['State'],Te=r['Te'],we=w[0],Be=b,De=D[0],Dstr=r['De'],wstr=r['we'],Bstr=r['Be'],astr=r['ae'],relD=D[1]/D[0],corr=corr,d=d,sig=s,pull=d/s,half=half(r['formula'])))
print(why,len(out),'molecules',len({x['id'] for x in out}))
pickle.dump(out,open('../work/r5_out.pkl','wb'))
s,S=summary('Kratzer all',[x['d'] for x in out],[x['pull'] for x in out])
g=[x for x in out if x['sig']<.05]; summary('  sigma<5%',[x['d'] for x in g],[x['pull'] for x in g])
g=[x for x in out if x['state'].startswith('X')]; summary('  ground states',[x['d'] for x in g],[x['pull'] for x in g])
print('exact within 0.3 sigma of rounding of D alone:',np.mean([abs(x['d'])<0.5*x['relD'] for x in out]))
fl=sorted([x for x in out if abs(x['pull'])/s>=4 and abs(x['d'])>=3*S],key=lambda x:-abs(x['d']))
print(len(fl)); 
for x in fl: print(x['iso'],x['mol'],x['state'],'Te',x['Te'],'we',x['wstr'],'Be',x['Bstr'],'ae',x['astr'],'De',x['Dstr'],'forced %.3g'%(4*x['Be']**3/x['we']**2),'ratio %.3f pull %.1f'%(np.exp(x['d']),x['pull']))
