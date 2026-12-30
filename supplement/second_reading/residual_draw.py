"""Repeats the draw behind residual_sample.tsv: random rows of relations 2, 15, 16 and 17 that the second reading kept, and rows of the first run that it left out.

usage: python second_reading/residual_draw.py FIRST_WORK FIRST_PAIRS SECOND_WORK
       FIRST_WORK   ATOMS/work of the first run (alpha.tsv, r1_pairs.tsv, r8_rows.tsv)
       FIRST_PAIRS  r9_pairs.pkl of the first run
       SECOND_WORK  ATOMS/work written by second_reading/run.py
Prints for every relation the numbers of rows and of rows beyond two errors, and whether the drawn rows are those of residual_sample.tsv. The verdicts were given by reading
the raw records of the ENSDF archive of 7 December 2026: right, wrong or undecided. For a row kept, wrong means that a value is copied, adopted or derived from the other side;
for a row left out, that both values are determinations of their own of one level or transition. The selection was frozen before the draw and not changed after it."""
import csv, collections, math, pickle, random, re, sys
from pathlib import Path
if len(sys.argv) != 4: raise SystemExit(__doc__)
OLD, PAIRS, NEW = sys.argv[1].rstrip('/') + '/', sys.argv[2], sys.argv[3].rstrip('/') + '/'
rd=lambda f:csv.DictReader(open(f,encoding='utf-8',newline=''),delimiter='\t')
def F(x):
    try: return float(x)
    except (TypeError,ValueError): return math.nan
def r2(W):
    D=collections.defaultdict(list); der=re.compile(r'from (the )?(e\(?level|level|q)|q\(\|a\)|calculat|deduc|from \|g|not observed|obscured|doublet|unresolved|assum|estimat|theor|by coin|from scheme',re.I)
    for r in rd(W+'alpha.tsv'):
        seg=' '.join(s for s in re.split(r'(?=\b(?:E|IA|HF|E,IA)\$)',r['com']) if not s.startswith(('IA$','HF$')))
        if der.search(seg) or r['q'] in('?','S'): continue
        if re.search(r'E(\([^)]*\))?\$[^$]*(from Q|obtained from Q|calculated|from \|g|E\(level\) values)',r['gen']): r['bad']=1
        D[r['ds']].append(r)
    out={}
    for L in D.values():
        if len(L)<2: continue
        f=lambda r:int(r['Ap'])/(int(r['Ap'])-4.0026); I=lambda r:0. if math.isnan(F(r['IA'])) else F(r['IA'])
        ref=max(L,key=lambda r:(I(r)+1e-9)/(F(r['dEa'])*f(r)))
        for r in L:
            if r is ref or r.get('bad'): continue
            d=F(r['Ea'])*f(r)+F(r['EL'])-F(ref['Ea'])*f(ref)-F(ref['EL']); e=[0. if math.isnan(F(x['dEL'])) else F(x['dEL']) for x in(r,ref)]; s=math.hypot(F(r['dEa'])*f(r),F(ref['dEa'])*f(ref),*e)
            out.setdefault((r['nuc'],r['id'],r['EL'],r['Ea']),dict(nuc=r['nuc'],sides=[(r['id'],'A',r['Els'],r['Ea']),(r['id'],'A',ref['Els'],ref['Ea'])],lev=r['Els'],d=d,s=s))
    return out
def r15(W):
    out={}
    for r in rd(W+'r1_pairs.tsv'):
        if r['derived']!='0' or r['clsA'] in('BEAM','NGR') or r['clsB'] in('BEAM','NGR'): continue
        v=[F(r[k]) for k in('RArefv','RAg','RBref','RBg')]; e=[F(r[k]) for k in('dRAref','dRAg','dRBref','dRBg')]; rel=[y/x for x,y in zip(v,e)]
        if max(rel)>.5: continue
        g=tuple(sorted([(r['Eg'],v[1],v[3]),(r['Eref'],v[0],v[2])])); k=(r['nuc'],r['Elev'],r['idA'],r['idB'],g)
        out.setdefault(k,dict(nuc=r['nuc'],lev=r['Elev'],sides=[(r['idA'],'I',r['Eg'],r['RAg'],r['Eref'],r['RArefv']),(r['idB'],'I',r['Eg'],r['RBg'],r['Eref'],r['RBref'])],d=math.log(v[1]/v[0]/(v[3]/v[2])),s=math.sqrt(sum(x*x for x in rel))))
    return out
def r16(W):
    L=collections.defaultdict(list); out={}
    for r in rd(W+'r8_rows.tsv'): L[r['nuc'],r['Elev']].append(r)
    for k,v in L.items():
        for i in range(len(v)):
            for j in range(i+1,len(v)):
                x,y=v[i],v[j]
                if x['ds']==y['ds'] or abs(math.log(F(x['T'])/F(y['T'])))<1e-6: continue
                out.setdefault((*k,x['ds'],y['ds'],x['T'],y['T']),dict(nuc=k[0],lev=k[1],sides=[(x['id'],'T',int(x['ds']),F(x['T'])),(y['id'],'T',int(y['ds']),F(y['T']))],d=math.log(F(x['T'])/F(y['T'])),s=math.hypot(F(x['rel']),F(y['rel']))))
    return out
def r17(W):
    out={}
    for n,l,x,y in pickle.load(open(PAIRS if W==OLD else W+'r9_pairs.pkl','rb')): out.setdefault((n,l,x[3],x[0],y[3],y[0]),dict(nuc=n,lev=l,sides=[(x[3],'E',x[0],x[1]),(y[3],'E',y[0],y[1])],d=x[0]-y[0],s=math.hypot(x[1],y[1])))
    return out
ALL={2:r2,15:r15,16:r16,17:r17}

SEED, SIZE = 20270117, {2: (60, 40), 15: (80, 40), 16: (80, 40), 17: (80, 40)}
J = collections.defaultdict(list); [J[int(r['relation']), r['part']].append((r['nuclide'], r['level_keV'], r['data_set_1'], r['data_set_2'], r['abs_d_over_s'])) for r in rd(Path(__file__).with_name('residual_sample.tsv'))]
for k, f in ALL.items():
    o, n = f(OLD), f(NEW); far = lambda D: sum(round(abs(x['d']) / x['s'], 9) > 2 for x in D)
    for part in ('kept', 'left out'):
        r = part != 'kept'; src = o if r else n; pop = sorted(set(o) - set(n) if r else n, key=str); S = [src[q] for q in random.Random(SEED + 10 * k + r).sample(pop, SIZE[k][r])]
        same = [(str(x['nuc']), str(x['lev']), x['sides'][0][0], x['sides'][1][0], f"{abs(x['d']) / x['s']:.2f}") for x in S] == J[k, part]
        print(f"relation {k}, {part}: {len(pop)} rows, {far(src[q] for q in pop)} beyond two errors; sample of {len(S)}", 'as in residual_sample.tsv' if same else 'DIFFERS from residual_sample.tsv')
