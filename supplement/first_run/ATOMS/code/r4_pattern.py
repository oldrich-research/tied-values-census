import pickle,re,numpy as np,glob
from common import *
from collections import defaultdict,Counter
from scipy.stats import fisher_exact
o,T,Z=pickle.load(open('../work/r4_out.pkl','rb'))
bad={(r['el'],r['line']):r for r in rd('../work/r4_lines.tsv')}
l={'K':(0,.5),'L1':(0,.5),'L2':(1,.5),'L3':(1,1.5)}
for s in 'MNO':
    l.update({s+'1':(0,.5),s+'2':(1,.5),s+'3':(1,1.5),s+'4':(2,1.5),s+'5':(2,2.5),s+'6':(3,2.5),s+'7':(3,3.5)})
E1=lambda a,b: abs(l[a][0]-l[b][0])==1 and abs(l[a][1]-l[b][1])<=1
cnt=defaultdict(lambda:[0,0]); typ=defaultdict(lambda:[0,0]); el=Counter()
TH={}
for f in glob.glob('../data/xray/*.tsv'):
    for ln in open(f,encoding='latin-1'):
        c=ln.rstrip('\n').split('\t')+['']*6
        if len(c)>15 and c[0] in Z and c[3]: TH[(c[0],c[2].strip())]=(float(c[3]),float(c[4] or 0))
dv=defaultdict(list)
for e,t in T.items():
    L=[k for k in t if 'edge' not in k]
    if len(L)<8: continue
    deg=Counter(h for k in L for h in re.findall(r'[KLMNOP]\d?',k))
    for k in L:
        a,b=re.findall(r'[KLMNOP]\d?',k)
        if deg[a]<2 or deg[b]<2: continue
        f=E1(a,b); w=(e,k) in bad; 
        for h in(half(e),'AB'): cnt[(h,'allowed' if f else 'forbidden')][int(w)]+=1
        typ[k][int(w)]+=1
        if (e,k) in TH: dv['allowed' if f else 'forbidden'].append(((t[k][0]-TH[(e,k)][0])/(t[k][1]**2+TH[(e,k)][1]**2)**.5,half(e)))
for k,v in sorted(cnt.items()): print(k,'good %d bad %d share %.3f'%(v[0],v[1],v[1]/sum(v)))
for h in('A','B','AB'): print(h,'odds, p',fisher_exact([[cnt[(h,'forbidden')][1],cnt[(h,'forbidden')][0]],[cnt[(h,'allowed')][1],cnt[(h,'allowed')][0]]]))
print('independent check against theory only: share |pull|>3:',{k:(len(v),round(np.mean([abs(x[0])>3 for x in v]),3)) for k,v in dv.items()})
print('by line',sorted(((k,v) for k,v in typ.items() if v[1]),key=lambda t:-t[1][1]))
th=[r for r in bad.values() if r['theory_eV']]; n=sum(r['theory_sides_with']=='loops' for r in th); print('theory sides with loops',n,'of',len(th),'sign p',sign_p([1]*n+[-1]*(len(th)-n))[2])
q=[r for r in th if abs(float(r['diff']))>3*max(float(r['sigma_theory']),1)]; print('  among those |diff|>3 sigma_theory:',sum(r['theory_sides_with']=='loops' for r in q),'of',len(q))
f=[r for r in bad.values() if not E1(*re.findall(r'[KLMNOP]\d?',r['line']))]; print('forbidden bad lines: published too high',sum(float(r['diff'])>0 for r in f),'of',len(f))
