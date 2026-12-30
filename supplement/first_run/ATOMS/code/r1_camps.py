"""Levels whose branching ratio splits into two camps of data sets (>=2 sets each)."""
import pickle,re,sys
exec(open('r1_build.py').read().split("rows=[];c=Counter()")[0])
from common import wmean
import numpy as np, itertools
res=[];nl=0;n3=0
for nuc,L in by.items():
    ad=[d for k,d in L if k=='ADOPTED' and d['levels']]
    if not ad: continue
    ad=max(ad,key=lambda d:sum(len(l['g']) for l in d['levels']))
    AL=[(l['E'],i) for i,l in enumerate(ad['levels']) if l['E'] is not None and not re.search('[A-Z]',l['Es'])]
    st=defaultdict(dict)
    for n,(k,d) in enumerate(L):
        if k=='ADOPTED': continue
        ft=foot2(d); gen=ft.get('ALL',''); alld=bool(re.search(r'adopted|branching',gen,re.I))
        if alld: continue
        for l in d['levels']:
            if l['E'] is None or l['E']<=0 or len(l['g'])<2 or re.search('[A-Z]',l['Es']): continue
            tol=max(1.5,3*(l['dE'] or 0)); near=sorted((abs(e-l['E']),i) for e,i in AL if abs(e-l['E'])<max(15,3*tol))
            if not near or near[0][0]>tol or (len(near)>1 and near[1][0]<max(1.0,2*near[0][0])): continue
            ag=ad['levels'][near[0][1]]['g']
            for g in l['g']:
                if g['E'] is None or g['RI'] is None or g['RI']<=0 or g['flag'] in '*&@' or g['q'] in '?S': continue
                err=g['dRI'] if g['dRI'] else 0.25*g['RI']
                txt=ritext(g)+' '+(ft.get(g['flag'],'') if g['flag']!=' ' else '')
                if BAD.search(txt): continue
                m=sorted((abs(x['E']-g['E']),j) for j,x in enumerate(ag) if x['E'] is not None)
                if not m or m[0][0]>max(1.0,3*(g['dE'] or 0)) or (len(m)>1 and m[1][0]<2.0): continue
                if ag[m[0][1]]['flag'] in '*&@': continue
                st[near[0][1]].setdefault(n,{})[m[0][1]]=(g['RI'],max(err,.05*g['RI']))
    for ai,s in st.items():
        nl+=1
        if len(s)<4: continue
        n3+=1
        gs=sorted({j for v in s.values() for j in v})
        best=None
        for a,b in itertools.combinations(gs,2):
            q=[(np.log(v[b][0]/v[a][0]),((v[b][1]/v[b][0])**2+(v[a][1]/v[a][0])**2)**.5,n) for n,v in s.items() if a in v and b in v]
            if len(q)<4: continue
            q.sort()
            for c in range(2,len(q)-1):
                A,B=q[:c],q[c:]
                ma,ea,ba=wmean([x[0] for x in A],[x[1] for x in A]); mb,eb,bb=wmean([x[0] for x in B],[x[1] for x in B])
                sep=(mb-ma)/(ea**2+eb**2)**.5
                gap=B[0][0]-A[-1][0]
                if mb-ma>np.log(2) and sep>5 and ba<2 and bb<2 and gap>0.35:
                    sc=(mb-ma)*min(sep,15)
                    if best is None or sc>best[0]: best=(sc,sep,mb-ma,a,b,A,B,ba,bb)
        if best: res.append((best[0],nuc,ad['levels'][ai],best,L,ad['levels'][ai]['g']))
print('levels',nl,'with >=4 sets',n3,'camps',len(res))
res.sort(key=lambda t:-t[0])
for sc,nuc,l,b,L,g in res[:60]:
    print(f"{nuc} {l['Es']} {l['J']} T={l['T']} | {g[b[3]]['Es']}({g[b[3]]['M']}) vs {g[b[4]]['Es']}({g[b[4]]['M']}) factor {np.exp(b[2]):.2f} sep {b[1]:.1f}")
    for nm,G in(('  low ',b[5]),('  high',b[6])): print(nm,'; '.join(f"{L[n][1]['id'][:30]}: {np.exp(x):.3g}±{100*e:.0f}%" for x,e,n in G))
pickle.dump([(r[1],r[2]['Es'],r[2]['J'],r[3][:5],[(L_[1]['id'],L_[1]['ref']) for L_ in r[4]]) for r in res],open('../work/camps.pkl','wb'))
