"""R10 rank-one test: P(production i, final state j) = a_i * b_j for one unstable particle X. All single measurements in PDG 2026 incl. products kept in footnotes."""
import sqlite3,re,csv
from collections import defaultdict,Counter
c=sqlite3.connect('../data/pdgall-2026.0.sqlite')
N=lambda s:re.sub(r'\(\)','',re.sub(r'\s+',' ',s.replace('^','').replace('**','').replace('{','').replace('}',''))).replace('~',' ').strip()
def val(s):
    s=s.strip(); m=re.match(r'^\(?\s*([\d.]+)((?:\s*(?:\+-\s*[\d.]+|\+\s*[\d.]+\s*-\s*[\d.]+))+)\s*\)?\s*(?:E([+-]?\d+)|(%))?',s)
    if not m: return None
    v=float(m.group(1)); hi2=lo2=0
    for a,b,d in re.findall(r'\+-\s*([\d.]+)|\+\s*([\d.]+)\s*-\s*([\d.]+)',m.group(2)):
        f=lambda x: float(x.rstrip('.'))
        if a: hi2+=f(a)**2; lo2+=f(a)**2
        else: hi2+=f(b)**2; lo2+=f(d)**2
    k=10.0**int(m.group(3)) if m.group(3) else .01 if m.group(4) else 1
    return v*k,((hi2+lo2)/2)**.5*k
rows=[]
Q="""select m.id,m.pdgid,p.description,r.document_id,r.publication_year from pdgmeasurement m join pdgid p on p.id=m.pdgid_id join pdgreference r on r.id=m.pdgreference_id where p.data_type='BR'"""
ms=c.execute(Q).fetchall(); ft=defaultdict(list)
for a,b in c.execute("select mf.pdgmeasurement_id,f.text from pdgmeasurement_footnote mf join pdgfootnote f on f.id=mf.pdgfootnote_id"): ft[a].append(b or '')
va=defaultdict(list)
for r in c.execute("select pdgmeasurement_id,value,error_positive,error_negative,limit_type,unit_text,used_in_average,used_in_fit from pdgmeasurement_values order by sort"): va[r[0]].append(r[1:])
U={'eV':1.,'keV':1e3,'MeV':1e6,'GeV':1e9}
def dec(s): # 'X --> f'
    s=N(s); i=s.find(' --> '); return (s[:i],s[i+5:]) if i>0 else None
def short(X): return re.sub(r'\s','',X)
def contains(f,X): 
    toks=re.split(r'\s+',f); return X in f and (X in toks or any(t==X for t in re.split(r'\s+(?![^()]*\))',f)))
def add(X,prod,f,v,e,ref,yr,src,pid):
    if v and e and v>0 and e/v<.6: rows.append([X,N(prod),N(f),v,e,ref.strip(),yr,src,pid])
for mid,pid,desc,ref,yr in ms:
    d=N(desc); F=' '.join(ft[mid]); vs=va[mid]
    if not vs: continue
    v,ep,em,lim,unit,ua,uf=vs[0]
    if re.search('superseded',F,re.I): continue
    if lim: continue
    # footnote products
    m=re.search(r'reports \[(.+?)\] \* \[B\((.+?)\)\] = ([^w,;]+?)(?: which|,|$| \()',F)
    m2=re.search(r'reports ([^\[]+?) from a measurement of \[(.+?)\] \* \[B\((.+?)\)\] assuming B\((.+?)\) = ([^,]+?),',F)
    got=False
    if m or m2:
        if m: A,B,x=m.group(1),m.group(2),val(m.group(3)); fac=1
        else:
            A,B=m2.group(2),m2.group(3); x=val(m2.group(1)); w=val(m2.group(5)) or ((float(re.match(r'[\d.]+',m2.group(5)).group())*10.0**int((re.search(r'E(-?\d+)',m2.group(5)) or [0,'0'])[1]),0) if re.match(r'[\d.]+',m2.group(5)) else None); fac=w[0] if w else None
        a=re.match(r'^G\((.+)\)/G\(total\)$',N(A)); b=dec(B)
        if a and b and x and fac and ',' not in N(A):
            a=dec(a.group(1))
            if a:
                # which is the unstable intermediate?
                if a[0] in b[1] and contains(b[1],a[0]): add(a[0],b[0]+' --> '+b[1],a[1],x[0]*fac,x[1]*fac,ref,yr,'footnote',pid)
                elif b[0] in a[1]: add(b[0],a[0]+' --> '+a[1],b[1],x[0]*fac,x[1]*fac,ref,yr,'footnote',pid)
        got=True
    if got: continue
    if re.search(r'reports|divid|not independent|calculated|using.*product|we (use|rescale|multiply)|assum',F,re.I) and not re.search(r'^\S+ reports',F) is None: continue
    if v is None or not ep: continue
    e=(ep+abs(em or ep))/2; u=U.get(unit,1.)
    m=re.match(r'^G\((.+?)\)(/G\(total\))? \* G\((.+?)\)/G\(total\)$',d)
    if m:
        a,b=dec(m.group(1)),dec(m.group(3))
        if not a or not b: continue
        cp=('e+ e-','gamma gamma','mu+ mu-')
        if a[0]==b[0]:
            k='B' if m.group(2) else 'Gamma'
            if a[1] in cp[:2] and b[1] not in cp[:2]: add(a[0],k+'('+a[1]+')',b[1],v*u,e*u,ref,yr,'node',pid)
            elif b[1] in cp[:2]: add(a[0],k+'('+b[1]+')',a[1],v*u,e*u,ref,yr,'node',pid)
        elif a[0] in b[1]: add(a[0],b[0]+' --> '+b[1],a[1],v,e,ref,yr,'node',pid)
        elif b[0] in a[1]: add(b[0],a[0]+' --> '+a[1],b[1],v,e,ref,yr,'node',pid)
        continue
    m=re.match(r'^G\((.+)\)/G\(total\)$',d)
    if m and ')/G(' not in m.group(1) and ') *' not in m.group(1):
        if re.search(r'reports|divide|rescale|not independent|derived|calculated',F,re.I): continue
        a=dec(m.group(1))
        if a and ' --> ' not in a[1]: add(a[0],'absolute',a[1],v,e,ref,yr,'node',pid)
with open('../work/r10_rows.tsv','w') as g:
    w=csv.writer(g,delimiter='\t'); w.writerow('X prod f v e ref yr src pdgid'.split()); w.writerows(rows)
S=defaultdict(lambda:defaultdict(set))
for r in rows: S[r[0]][r[1]].add(r[2])
best=[]
for X,p in S.items():
    # loops: edges-nodes+components in bipartite graph
    E={(i,j) for i,f in p.items() for j in f}; par={}
    def find(a):
        par.setdefault(a,a)
        while par[a]!=a: a=par[a]
        return a
    l=0
    for i,j in E:
        a,b=find(('p',i)),find(('f',j))
        if a==b: l+=1
        else: par[a]=b
    if l: best.append((l,X,len(p),len(E)))
best.sort(reverse=True); print(len(rows),'rows; particles with loops',len(best),'loops',sum(b[0] for b in best)); print(best[:40])
