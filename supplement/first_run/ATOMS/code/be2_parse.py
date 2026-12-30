"""Parse Table of experimental B(E2), tau (Pritychenko et al. 2016 arXiv source) and E(2+), alpha_T tables. No comparison."""
import re,csv
T=open('../data/be2/PritychenkoBE6ModPDF.tex',encoding='latin-1').read()
i=T.index('\\label{tableExp}'); j=T.index('\\end{longtable}',i); body=T[i:j]
def val(s):
    s=s.replace('$','').replace('{','').replace('}','').replace(' ','').replace('\\','')
    if not s or s[0] in '<>≤≥' or 'le' in s or 'ge' in s or 'sim' in s: return None
    m=re.match(r'^([\d.]+)(?:E([+-]?\d+)|x10\^([+-]?\d+)|times10\^([+-]?\d+))?((?:\([^)]*\))*)(?:E([+-]?\d+)|x10\^([+-]?\d+)|times10\^([+-]?\d+))?$',s)
    if not m: return ('BAD',s)
    v=float(m.group(1)); dec=len(m.group(1).split('.')[1]) if '.' in m.group(1) else 0
    ex=next((int(x) for x in (m.group(2),m.group(3),m.group(4),m.group(6),m.group(7),m.group(8)) if x),0)
    errs=re.findall(r'\(([^)]*)\)',m.group(5)); lo2=hi2=0
    if not errs: return None
    for e in errs:
        a=re.match(r'^\^\+([\d.]+)_-([\d.]+)$',e) or None
        b=re.match(r'^_-([\d.]+)\^\+([\d.]+)$',e)
        u=lambda x: float(x) if '.' in x else int(x)*10.0**-dec
        if a: hi,lo=u(a.group(1)),u(a.group(2))
        elif b: lo,hi=u(b.group(1)),u(b.group(2))
        elif re.match(r'^[\d.]+$',e): lo=hi=u(e)
        else: return ('BAD',s)
        lo2+=lo*lo; hi2+=hi*hi
    f=10.0**ex
    return v*f,lo2**.5*f,hi2**.5*f
rows=[];bad=[]
for ln in body.split('\n'):
    if ln.count('&')<9 or not ln.strip().startswith('$^{'): continue
    c=[x.strip() for x in ln.split('&')]
    nu=re.match(r'\$\^\{(\d+)\}\$(\w+)',c[0])
    if not nu: bad.append(ln[:60]);continue
    be,wu,ta=val(c[1]),val(c[2]),val(c[3])
    for x in(be,ta):
        if x and x[0]=='BAD': bad.append(ln[:120])
    ref=re.search(r'cite\{([^}]*)\}',c[9]); com=c[10].replace('\\\\','').strip() if len(c)>10 else ''
    rows.append([int(nu.group(1)),nu.group(2),*(be if be and be[0]!='BAD' else ('','','')),*(ta if ta and ta[0]!='BAD' else ('','','')),c[5],c[6],c[7],c[8].replace('$','').replace('{','').replace('}',''),ref.group(1) if ref else '',com])
with open('../work/be2_meas.tsv','w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow('A El BE2 BE2lo BE2hi tau tlo thi beam target energy method ref com'.split()); w.writerows(rows)
from collections import Counter
print(len(rows),'bad',len(bad),bad[:12]); print(Counter(r[11] for r in rows).most_common(40)); print(Counter(r[13] for r in rows).most_common(20))
# E2+, alpha tables
i=T.index('\\label{tableAdopted}'); j=T.index('\\end{longtable}',i); print(T[i:i+1800])
