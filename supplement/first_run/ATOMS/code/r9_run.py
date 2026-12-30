"""R9 one transition, one energy: gamma energies of the same transition in different data sets; energy scale of communities."""
import pickle,re,sys
src=open('r1_build.py').read().split("rows=[];c=Counter()")[0]; exec(src)
from common import *
P=[]
for nuc,L in by.items():
    ad=[d for k,d in L if k=='ADOPTED' and d['levels']]
    if not ad: continue
    ad=max(ad,key=lambda d:sum(len(l['g']) for l in d['levels']))
    AL=[(l['E'],i) for i,l in enumerate(ad['levels']) if l['E'] is not None and not re.search('[A-Z]',l['Es'])]
    if not AL: continue
    st=defaultdict(dict)
    for n,(k,d) in enumerate(L):
        if k=='ADOPTED': continue
        gen=' '.join(t for rt,_,t in d['com'] if rt=='G' and re.match(r'^\s*(E|E,RI|E,[A-Z,]*)\$',t.strip()))
        if re.search('adopted|recommended|from[^.;]*decay|curved',gen,re.I): continue
        for l in d['levels']:
            if l['E'] is None or l['E']<=0 or re.search('[A-Z]',l['Es']): continue
            tol=max(1.0,3*(l['dE'] or 0)); near=sorted((abs(e-l['E']),i) for e,i in AL if abs(e-l['E'])<15)
            if not near or near[0][0]>tol or (len(near)>1 and near[1][0]<max(1.0,2*near[0][0])): continue
            ag=ad['levels'][near[0][1]]['g']
            for g in l['g']:
                if g['E'] is None or not g['dE'] or g['dE']>0.5 or g['flag'] in '*&@' or g['q'] in '?S': continue
                t=' '.join(x[2] for x in g['com'] if 'E$' in x[2] or 'E,' in x[2])
                if re.search('adopted|from[^.;]*decay|calcul|from level|doublet|deduc|recommend',t,re.I): continue
                m=sorted((abs(x['E']-g['E']),j) for j,x in enumerate(ag) if x['E'] is not None)
                if not m or m[0][0]>1.5 or (len(m)>1 and m[1][0]<3): continue
                st[(near[0][1],m[0][1])][n]=(g['E'],g['dE'],k,d['id'],d['ref'],g['RI'])
    for (ai,j),s in st.items():
        ks=sorted(s)
        for a in range(len(ks)):
            for b in range(a+1,len(ks)):
                x,y=s[ks[a]],s[ks[b]]
                if x[0]==y[0]: 
                    if x[1]==y[1]: continue
                P.append((nuc,ad['levels'][ai]['Es'],x,y))
pickle.dump(P,open('../work/r9_pairs.pkl','wb'))
print(len(P),'pairs',len({(p[0],p[1]) for p in P}),'levels',len({p[0] for p in P}),'nuclides')
