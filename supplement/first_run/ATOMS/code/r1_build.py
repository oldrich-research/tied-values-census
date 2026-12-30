"""R1: build pairs (level, gamma pair, two feeding modes). Writes work/r1_pairs.tsv with intensities; counting only, comparison is in r1_run.py"""
import pickle,re,csv
from collections import defaultdict,Counter
ds=pickle.load(open('../work/ensdf.pkl','rb'))
BAD=re.compile(r'adopted|branching|from[^.;]*decay|from[^.;]*\([a-z0-9|{}+]+,|in[^.;]*\{\+|balance|deduc|estimat|calcul|assum|from i\(|from ce|from i\|?g?\+|divided|undivid|multipl|doublet|contam|unresol|composite|complex|includ|impur|correct|total intensity|limit|theor|other placement|normaliz',re.I)
def ritext(g):
    o=[]
    for _,c,t in g['com']:
        t=t.strip(); m=re.match(r'^([A-Z0-9,()a-z&@*]+)\$',t)
        if c in ' 1': on=(m and 'RI' in m.group(1)) or (not m and ('I|g' in t or 'ntens' in t or 'ranching' in t))
        if on: o.append(t)
    return ' '.join(o)
def cls(i):
    i=i.upper()
    if 'ADOPTED' in i: return 'ADOPTED'
    if 'B-N DECAY' in i or 'B-P' in i or 'P DECAY' in i and 'EC' not in i: return None
    if 'B- DECAY' in i: return 'B-'
    if 'EC DECAY' in i or 'B+ DECAY' in i:  return 'EC'
    if 'IT DECAY' in i: return 'IT'
    if re.search(r'\bA DECAY',i): return 'A'
    if '(N,G)' in i and re.search(r'TH(ERMAL)?\b|E=TH|0\.025',i): return 'NG'
    if '(N,G)' in i: return 'NGR'
    if re.search(r'\(.*G.*\)',i) and '(' in i: return 'BEAM'
    return None
def foot(d):
    m={}
    for rt,cont,t in d['com']:
        if rt=='G':
            mm=re.match(r"^\s*((?:[A-Z]+(?:\([^)]*\))?,?\s*)+)\$",t)
            if mm:
                for f,ls in re.findall(r'([A-Z]+)(?:\(([^)]*)\))?',mm.group(1)):
                    if f in('RI','TI'):
                        for x in (ls.replace(',','') if ls else ['ALL']): m.setdefault(x,[]).append(t)
    # continuation lines: append to previous
    return m
def foot2(d):
    m=defaultdict(str);cur=[]
    for rt,cont,t in d['com']:
        if rt!='G': cur=[];continue
        if cont in ' 1':
            cur=[]
            mm=re.match(r"^\s*([A-Z0-9,()a-z&@*]+)\$",t.strip())
            if mm:
                for f,ls in re.findall(r'([A-Z]+)(?:\(([^)]*)\))?',mm.group(1)):
                    if f=='RI' or f=='E' and 'intens' in t: cur+= list(ls.replace(',','')) if ls else ['ALL']
        for x in cur: m[x]+=' '+t.strip()
    return m
by=defaultdict(list)
for d in ds:
    k=cls(d['id'])
    if k and not re.match(r'^\d+$',d['nuc']): by[d['nuc']].append((k,d))
rows=[];c=Counter()
for nuc,L in by.items():
    ad=[d for k,d in L if k=='ADOPTED' and d['levels']]
    if not ad: continue
    ad=max(ad,key=lambda d:sum(len(l['g']) for l in d['levels']))
    AL=[(l['E'],i) for i,l in enumerate(ad['levels']) if l['E'] is not None and not re.search('[A-Z]',l['Es'])]
    if not AL: continue
    store=defaultdict(dict) # (adlevel)->{dataset idx:{gidx:(RI,dRI)}}
    info={}
    for n,(k,d) in enumerate(L):
        if k=='ADOPTED': continue
        ft=foot2(d); gen=ft.get('ALL','')
        alld=bool(re.search(r'adopted|branching',gen,re.I))
        info[n]=(k,d['id'],d['ref'],d['date'])
        for l in d['levels']:
            if l['E'] is None or l['E']<=0 or len(l['g'])<2 or re.search('[A-Z]',l['Es']): continue
            tol=max(1.5,3*(l['dE'] or 0))
            near=sorted((abs(e-l['E']),i) for e,i in AL if abs(e-l['E'])<max(15,3*tol))
            if not near or near[0][0]>tol: continue
            if len(near)>1 and near[1][0]<max(1.0,2*near[0][0]): 
                c['ambig level']+=1; amb=True
                continue
            ai=near[0][1]; ag=ad['levels'][ai]['g']
            for g in l['g']:
                if g['E'] is None or g['RI'] is None or g['RI']<=0 or not g['dRI']: continue
                if g['flag'] in '*&@' or g['q'] in '?S': c['flag']+=1; continue
                txt=ritext(g)+' '+(ft.get(g['flag'],'') if g['flag']!=' ' else '')
                bad=bool(BAD.search(txt)) or alld
                m=sorted((abs(x['E']-g['E']),j) for j,x in enumerate(ag) if x['E'] is not None)
                if not m or m[0][0]>max(1.0,3*(g['dE'] or 0)) or (len(m)>1 and m[1][0]<2.0): continue
                if ag[m[0][1]]['flag'] in '*&@' or ag[m[0][1]]['q'] in '?S': c['adopted flag']+=1; continue
                if m[0][1] in store[ai].get(n,{}): store[ai][n][m[0][1]]=None
                else: store[ai].setdefault(n,{})[m[0][1]]=(g['RI'],g['dRI'],bad,g['E'])
    for ai,s in store.items():
        al=ad['levels'][ai]; ks=sorted(s)
        for a in range(len(ks)):
            for b in range(a+1,len(ks)):
                A={j:v for j,v in s[ks[a]].items() if v}; B={j:v for j,v in s[ks[b]].items() if v}
                co=sorted(set(A)&set(B))
                if len(co)<2: continue
                # reference gamma: strongest by product in both
                ref=max(co,key=lambda j:A[j][0]*B[j][0]/(max(v[0] for v in A.values())*max(v[0] for v in B.values())))
                for j in co:
                    if j==ref: continue
                    rows.append([nuc,al['Es'],al['J'],al['T'],ad['levels'][ai]['g'][ref]['Es'],ad['levels'][ai]['g'][j]['Es'],
                      info[ks[a]][0],info[ks[a]][1],info[ks[b]][0],info[ks[b]][1],*A[ref][:2],*A[j][:2],*B[ref][:2],*B[j][:2],int(A[ref][2] or A[j][2] or B[ref][2] or B[j][2]),info[ks[a]][3],info[ks[b]][3],info[ks[a]][2],info[ks[b]][2],ad['levels'][ai]['g'][ref]['M'],ad['levels'][ai]['g'][j]['M']])
H='nuc Elev J T Eref Eg clsA idA clsB idB RArefv dRAref RAg dRAg RBref dRBref RBg dRBg derived dateA dateB refA refB Mref Mg'.split()
with open('../work/r1_pairs.tsv','w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(H); w.writerows(rows)
print(len(rows),c)
cc=Counter((min(r[6],r[8]),max(r[6],r[8]),r[18]) for r in rows); 
for k,v in sorted(cc.items()): print(k,v)
iso=[r for r in rows if r[6] not in('BEAM','NGR') and r[8] not in('BEAM','NGR') and not r[18]]
print('clean isotropic pairs',len(iso),'levels',len({(r[0],r[1]) for r in iso}),'nuclides',len({r[0] for r in iso}))
