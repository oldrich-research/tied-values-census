"""R1 on ionic liquids from ILThermo (state 2026-07): same formulas as r1_acoustic.py; new objects are salts absent from data/R1_acoustic.tsv."""
from lib import *
import r1_acoustic as a, glob, csv
idx={r[0]:r for r in json.load(open(RAW+'/il1.json'))['res']}
P={'Speed of sound':'u','Heat capacity at constant pressure':'cp','Heat capacity at vapor saturation pressure':'cp','Density':'rho'}
U=collections.defaultdict(lambda: collections.defaultdict(list)); C=collections.defaultdict(lambda: collections.defaultdict(list)); RH=collections.defaultdict(lambda: collections.defaultdict(list)); a.METH=collections.defaultdict(set); bad=0
for f in glob.glob(RAW+'/ilt/*.json'):
    x=json.load(open(f)); r=idx[os.path.basename(f)[:-5]]; k=P.get(r[2]); 
    if not k or set(r[3].split(';'))-{'Liquid','Gas'}: continue
    name=r[8]; mw=float(x['components'][0]['mw']); CMP.setdefault(name,(name,None)); hd=[h[0] for h in x['dhead']]
    it=next((i for i,h in enumerate(hd) if h.startswith('Temperature')),None); ip=next((i for i,h in enumerate(hd) if h.startswith('Pressure')),None)
    cT=cp=None
    for c in x.get('constr') or []:
        s=c if isinstance(c,str) else ' '.join(map(str,c)); g=re.search(r'([\d.]+)\s*$',s)
        if 'emperature' in s and g: cT=float(g.group(1))
        if 'ressure' in s and g: cp=float(g.group(1))
    ref=x['ref']['full']
    for row in x['data']:
        try: T=float(row[it][0]) if it is not None else cT; p=float(row[ip][0]) if ip is not None else (cp or 101.); y=float(row[-1][0]); u=float(row[-1][1])/2
        except (ValueError,IndexError,TypeError): bad+=1; continue
        if T is None: continue
        if k=='rho': RH[name][ref].append((T,p,y,u)); a.METH[('rho',name,ref)].add(x.get('expmeth') or '')
        elif p<=600:
            (U if k=='u' else C)[name][ref].append((T,y,u)); a.METH[(k,name,ref)].add(x.get('expmeth') or '')
    MASS_BY=globals().setdefault('MASS_BY',{}); MASS_BY[name]=mw
_mm=a.molmass; a.molmass=lambda f: _mm(f) if not (isinstance(f,tuple) or f in MASS_BY) else MASS_BY[f]
for n in list(CMP):
    if n in MASS_BY: CMP[n]=(n,n)
a.CMP=CMP
if __name__=='__main__':
    print('unreadable rows',bad,'salts u/cp/rho',len(U),len(C),len(RH))
    rows=a.run(U,C,RH,'R1_IL'); norm=lambda s:re.sub(r'[^a-z0-9]','',s.lower())
    old={norm(r['name']) for r in csv.DictReader((l for l in open(OUT+'/R1_acoustic.tsv') if l[0]!='#'),delimiter='\t')}
    d=np.array([r[17] for r in rows]); s=np.array([r[18] for r in rows]); new=np.array([norm(r[1]) not in old for r in rows])
    summary(d,s,'R1 IL all'); 
    if new.sum()>3: summary(d[new],s[new],'  new salts')
    for r,n in sorted(zip(rows,new),key=lambda z:-abs(z[0][17])): print(('N ' if n else '  ')+f"{r[1][:58]:58s} T={r[5]:.0f} kT={r[6]:.0f} ka={r[8]:.0f} u={r[11]:.0f} cp={r[13]:.0f} d={r[17]:+.3f} s={r[18]:.3f} n={r[19]},{r[20]},{r[21]}")
