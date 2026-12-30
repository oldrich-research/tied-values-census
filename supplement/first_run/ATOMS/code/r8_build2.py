"""R8 every level, one lifetime: T1/2 or width from different ENSDF data sets (all levels), by method class."""
import pickle,re,csv
from collections import defaultdict,Counter
from ensdf import num
ds=pickle.load(open('../work/ensdf.pkl','rb'))
U={'Y':3.156e7,'D':86400,'H':3600,'M':60,'S':1,'MS':1e-3,'US':1e-6,'NS':1e-9,'PS':1e-12,'FS':1e-15,'AS':1e-18}
HL=6.582119569e-16*0.6931472
def half(T,dT):
    m=re.match(r'^([\d.E+-]+)\s*([A-Z]+)$',T.strip())
    if not m or dT.strip()[:2] in('LT','GT','LE','GE','AP','SY','CA'): return None
    d=dT.strip(); a=re.fullmatch(r'\+(\d+)-(\d+)',d)
    if a: v,lo,_=num(m.group(1),a.group(2)); _,hi,_=num(m.group(1),a.group(1))
    else: v,lo,hi=num(m.group(1),d)
    if v is None or not lo or v<=0: return None
    e=(lo+hi)/2/v; u=m.group(2)
    if u in U: return v*U[u],e,'T'
    if u in('EV','KEV','MEV'): 
        if u=='MEV': return None   # ambiguous meV/MeV
        return HL/(v*{'EV':1,'KEV':1e3}[u]),e,'W'
    return None
def cls(d):
    i=d['id'].upper(); t=' '.join(x[2] for x in d['com']).lower()
    if 'ADOPTED' in i: return 'ADOPTED'
    if 'COULOMB' in i or 'COUL' in i: return 'COUL'
    if "(G,G')" in i or '(POL G,G' in i or '(G,G),' in i: return 'NRF'
    if "(E,E')" in i: return 'EE'
    if "(N,N'G)" in i or "(N,N')" in i: return 'NNG'
    if 'DECAY' in i and '(' not in i.replace('('+i.split('(')[-1],''): return 'DECAY'
    if 'DECAY' in i: return 'DECAY'
    if '(HI,' in i: return 'HI'
    m=re.match(r"^(\d+[A-Z]+|1H|2H|3H|4HE)\((POL )?([^,]+),([^)]*)\)",i.replace(' ,',','))
    if not m: return 'OTHER'
    b=m.group(3).strip()
    if b in('P','D','T','3HE','A','N','4HE'): return ('CAP-' if m.group(4).startswith('G') else 'LT-')+{'4HE':'A'}.get(b,b)
    if re.match(r'^\d+[A-Z]+',b) or b[0] in '0123456789': return 'HI'
    return 'OTHER'
der=re.compile(r'adopted|from[^.;]*(b\(e|coul|\(n,n|\(p,|\(\|a|\(g,g|\(\|g|\(e,e|decay|other|ref)|calcul|deduced from b|taken from',re.I)
by=defaultdict(list)
for n,d in enumerate(ds):
    if not re.match(r'^\d+$',d['nuc']): by[d['nuc']].append((n,cls(d),d))
rows=[];cc=Counter();drop=0
for nuc,L in by.items():
    ad=[d for _,k,d in L if k=='ADOPTED' and d['levels']]
    if not ad: continue
    ad=max(ad,key=lambda d:len(d['levels'])); AL=[(l['E'],i) for i,l in enumerate(ad['levels']) if l['E'] is not None and not re.search('[A-Z]',l['Es'])]
    for n,k,d in L:
        if k=='ADOPTED': continue
        gen=' '.join(t for rt,_,t in d['com'] if rt=='L' and re.match(r'^\s*T(\([^)]*\))?\$',t.strip()))
        for l in d['levels']:
            if l['E'] is None or l['E']<=0 or not l['T'] or re.search('[A-Z]',l['Es']): continue
            h=half(l['T'],l['dT'])
            if not h or h[1]>.5: continue
            com=' '.join(t for _,_,t in l['com'] if re.match(r'^\s*([A-Z,]*T|\s)',t))
            tt=' '.join(t for _,_,t in l['com'] if 'T$' in t or 'T1/2' in t.upper() or 'width' in t.lower() or 'DSA' in t or 'RDM' in t)
            isder=bool(der.search(tt) or der.search(gen))
            if isder:
                drop+=1
                if re.search(r'adopted|b\(e|calcul|deduced from b|taken from|evaluator',tt+' '+gen,re.I) or not re.search(r'\|t|(19|20)\d\d[A-Z][a-zA-Z]\w\w',tt): continue
            near=sorted((abs(e-l['E']),i) for e,i in AL); tol=max(1.5,3*(l['dE'] or 0))
            if near[0][0]>tol or (len(near)>1 and near[1][0]<max(1.0,2*near[0][0])): continue
            al=ad['levels'][near[0][1]]; rows.append([nuc,al['Es'],al['J'],n,k,d['id'],h[0],h[1],h[2],tt[:200].replace('\t',' '),gen[:200].replace('\t',' '),d['ref'],d['date'],int(isder)]); cc[k]+=1
with open('../work/r8_rows2.tsv','w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow('nuc Elev J ds cls id T rel kind com gen ref date late'.split()); w.writerows(rows)
print(len(rows),'dropped derived',drop,cc)
D=defaultdict(set)
for r in rows: D[(r[0],r[1])].add(r[3])
print('levels with >=2 sets',sum(len(v)>1 for v in D.values()),'nuclides',len({k[0] for k,v in D.items() if len(v)>1}))
