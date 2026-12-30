"""S1: weighed density against counted density for minerals; third value recomputed from formula, Z, cell."""
import sys; sys.path.insert(0,'code')
from lib import *
import hom_parse
M2=hom_parse.MASS2
import itertools
def fmass(s):
    """(min,max) mass of a formula string with comma alternatives"""
    s=re.split(r'\s{3,}|\(\?\)|[Ss]ynthetic|or ',s)[0]
    s=s.replace('²','·').replace('•','·').replace('∙','·').replace('¢','·').replace('*','·').replace('[','(').replace(']',')').replace('¤','').replace(';',',').replace('□','').replace('2−','').replace('−','-')
    s=re.sub(r'([A-Z][a-z]?)\s*\d?\s*\+\s*',r'\1',s)
    s=re.sub(r'\s+','',s)
    if re.search(r'[xyn](?![a-z])|[?≈~]|\d-\d',re.sub(r'[A-Z][a-z]?','E',s)): return None
    pos=0
    def group(end):
        nonlocal pos
        lo=hi=0.; alts=[]
        def num():
            nonlocal pos
            m=re.match(r'\d+\.?\d*|\.\d+',s[pos:]); 
            if m: pos+=len(m.group()); return float(m.group())
            return 1.
        mult=1.; base=(0.,0.)
        while pos<len(s):
            ch=s[pos]
            if ch in end: pos+=1; break
            if ch=='(':
                pos+=1; a,b=group(')'); n=num(); lo+=a*n; hi+=b*n
            elif ch==',': pos+=1; alts.append((lo,hi)); lo=hi=0.
            elif ch=='·':
                pos+=1; n=num(); a,b=group('·') ; lo+=a*n; hi+=b*n
                if pos<=len(s) and pos>0 and s[pos-1]=='·': pos-=1
            else:
                m=re.match(r'[A-Z][a-z]?',s[pos:])
                if not m: raise ValueError(s[pos:pos+5])
                e=m.group()
                if e not in M2:
                    if e[0] in M2: e=e[0]
                    else: raise ValueError(e)
                pos+=len(e); n=num(); lo+=M2[e]*n; hi+=M2[e]*n
        alts.append((lo,hi))
        return min(a for a,b in alts),max(b for a,b in alts)
    try: lo,hi=group('')
    except (ValueError,RecursionError): return None
    return (lo,hi) if lo>5 and hi/lo<3.5 else None
def volume(c,crys):
    c=c.replace(':','.')
    def g(p):
        m=re.search(p+r'\s*=\s*(\d+\.?\d*)',c); return float(m.group(1)) if m else None
    a=g(r'(?<![A-Za-z])a(?:\(rh\))?'); b=g(r'(?<![A-Za-z])b'); cc=g(r'(?<![A-Za-z])c')
    if not a: return None
    ang={}
    for n,p in (('al',r'(?:®|α|\\alpha)'),('be',r'(?:¯|β|\\beta)'),('ga',r'(?:°|γ)(?=\s*=)')):
        m=re.search(p+r'\s*=\s*(\d+\.?\d*)(?:\(\d+\))?\s*(?:[°±◦º]\s*(\d+\.?\d*)?(?:\(\d+\))?\s*[\'´0′]?)?',c)
        if m: ang[n]=float(m.group(1))+(float(m.group(2))/60 if m.group(2) and float(m.group(2))<60 and '.' not in m.group(1) else 0)
    hexa=('exagonal' in crys or 'rigonal' in crys) or re.search(r'Space Group:\s*(P|R)\s*-?\s*[36]',c)
    b=b or a; cc=cc or a
    if hexa and 'al' not in ang and not re.search(r'(?<![A-Za-z])b\s*=',c): return a*a*cc*np.sqrt(3)/2
    A,B,G=[np.radians(ang.get(k,90.)) for k in('al','be','ga')]
    if hexa and 'al' in ang and not re.search(r'(?<![A-Za-z])c\s*=',c): B=G=A
    q=1-np.cos(A)**2-np.cos(B)**2-np.cos(G)**2+2*np.cos(A)*np.cos(B)*np.cos(G)
    return a*b*cc*np.sqrt(q) if q>0 else None
def main():
    L=pickle.load(open('data/hom.pkl','rb')); rows=[]
    for x in L:
        if 'why' in x or not x['mv'] or not x['cv']: continue
        m=[v for v in x['mv'] if 0.8<v<24]; c=[v for v in x['cv'] if 0.8<v<24]
        if not m or not c: continue
        hd=re.sub(r'^\s*'+re.escape(x['name'].split('-')[0])+r'\S*','',x['head'],flags=re.I)
        fm=None
        for s in (hd,): 
            s=s.strip()
            if s: fm=fmass(s)
        V=None; Z=None
        try: Z=float(x['Z']); V=volume(x['cell'],x['crys'])
        except ValueError: pass
        own=(None,None)
        if fm and V and Z: own=(Z*fm[0]*1.660539/V,Z*fm[1]*1.660539/V)
        rows.append(dict(name=x['name'],mlo=min(m),mhi=max(m),clo=min(c),chi=max(c),dm=np.mean([min(m),max(m)]),dc=np.mean([min(c),max(c)]),mraw=x['meas'],craw=x['calc'],own=own,formula=hd.strip()[:120],year=x['year'],crys=x['crys'],cell=x['cell'],Z=x['Z'],V=V,chem=x['chem']))
    pickle.dump(rows,open('data/s1_rows.pkl','wb')); return rows
if __name__=='__main__':
    rows=main(); ow=[r for r in rows if r['own'][0]]
    print('objects',len(rows),'half A',sum(half(r['name'])=='A' for r in rows),'own value',len(ow))
    q=np.array([np.log(np.mean(r['own'])/r['dc']) for r in ow]); print('own/calc: median %.4f mad %.4f within 3%%: %.2f'%(np.median(q),mad(q),np.mean(abs(q)<.03)))
