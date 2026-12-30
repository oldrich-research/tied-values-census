"""Pattern search, HALF A ONLY."""
from common import *
import pickle,re
from collections import defaultdict
from scipy.stats import spearmanr
def sp(n,x,y): 
    r=spearmanr(x,y); print(f'   {n:36s} rho={r.statistic:+.3f} p={r.pvalue:.3g} n={len(x)}'); return r.pvalue
print('== R1'); R=[x for x in pickle.load(open('../work/r1_out.pkl','rb')) if x['half']=='A' and x['iso'] and x['derived']=='0']
def orient(x):
    # order: decay(B-,EC,IT,A) minus capture; EC minus B-
    o={'B-':0,'IT':0,'A':0,'EC':1,'NG':2}
    a,b=o[x['clsA']],o[x['clsB']]
    if a==b: return None
    return (x['d'] if b>a else -x['d'])   # earlier minus later : ln(g/ref) in decay - in capture
for nm,f in(('decay-capture',lambda x:(x['clsA']=='NG')!=(x['clsB']=='NG')),('B- minus EC',lambda x:{x['clsA'],x['clsB']}=={'B-','EC'})):
    o=[(orient(x),x) for x in R if f(x)]; d=np.array([t[0] for t in o]); s=np.array([t[1]['sig'] for t in o])
    dE=np.array([np.log(float(re.sub('[^0-9.]','',t[1]['Eg']))/float(re.sub('[^0-9.]','',t[1]['Eref']))) for t in o])
    I=np.array([np.log(min(float(t[1]['RAg'])/float(t[1]['RArefv']),float(t[1]['RBg'])/float(t[1]['RBref']))) for t in o])
    # intensity weak measure symmetrical : mean of both logs
    I=np.array([.5*(np.log(float(t[1]['RAg'])/float(t[1]['RArefv']))+np.log(float(t[1]['RBg'])/float(t[1]['RBref']))) for t in o])
    E=np.array([float(re.sub('[^0-9.]','',t[1]['Elev'])) for t in o]); cross=np.array([abs(float(re.sub('[^0-9.]','',t[1]['Eg']))-e)<3 for t,e in zip(o,E)])
    print(nm,'n',len(d),'median',np.median(d),'sign',sign_p(d))
    sp('vs ln(Eg/Eref)',dE,d/s);sp('vs ln I (weak)',I,d/s);sp('vs Elev',E,d/s)
    print('   weak lines I<e^-2:',np.median(d[I<-2]),sign_p(d[I<-2]),' strong:',np.median(d[I>=-1]),sign_p(d[I>=-1]))
    print('   crossover to gs:',cross.sum(),np.median(d[cross]),sign_p(d[cross]),' low E (<0.3 of ref):',np.median(d[dE<-1.2]),sign_p(d[dE<-1.2]))
print('== R2'); out,G,AD=pickle.load(open('../work/r2_out.pkl','rb')); a=[x for x in out if x['half']=='A']
d=np.array([x['d'] for x in a]);p=np.array([x['pull'] for x in a]);t=np.array([x['lnT'] for x in a]);E=np.array([x['E'] for x in a]);A=np.array([x['A'] for x in a])
sp('vs ln tau',t,p);sp('vs E',E,p);sp('vs A',A,p)
DOP={'RDM','RDDS','TRDM','RDM/ TDSA','TDSA/ RDM','TDSA','DSAM','DSA','RSM'}
f=np.array([np.mean([y[2] in DOP for y in x['g']['T']]) for x in a]); print('  Doppler only: n',(f==1).sum(),np.median(d[f==1]),sign_p(d[f==1]),' electronic only',(f==0).sum(),np.median(d[f==0]),sign_p(d[f==0]))
for lo,hi in((-3,0),(0,1.1),(1.1,3),(3,5),(5,9)):
    m=(t>lo)&(t<=hi)&(f==1); 
    if m.sum()>3: print('  Doppler ln tau',lo,hi,m.sum(),np.median(d[m]),wmean(d[m],[x['sig'] for x,mm in zip(a,m) if mm]))
print('== R4'); o,T,Z=pickle.load(open('../work/r4_out.pkl','rb')); o=[x for x in o if x['half']=='A']
for pr in('L1-L3','L1-L2','L2-L3'):
    e=[x for x in o if x['pair']==pr and x['c']=='edge']; 
    r=[x for x in e if 57<=x['Z']<=71]; q=[x for x in e if not 57<=x['Z']<=71]
    print(pr,'edge rare earths',len(r),np.median([x['d'] for x in r]) if r else '',sign_p([x['d'] for x in r]),'others',len(q),np.median([x['d'] for x in q]) if q else '',sign_p([x['d'] for x in q]))
print('== R5'); o=[x for x in pickle.load(open('../work/r5_out.pkl','rb')) if x['half']=='A' and abs(x['d'])<np.log(3)]
d=np.array([x['d'] for x in o]);p=np.array([x['pull'] for x in o])
g=np.array([x['state'].startswith('X') for x in o]); hy=np.array([bool(re.search('H|D|T(?![a-z])',x['mol'])) and not re.search('H[a-z]',x['mol']) for x in o]); pi=np.array(['Σ' not in x['state'] for x in o]); trip=np.array([bool(re.search(r'\b3[ΣΠΔ]',x['state'])) for x in o]); ion=np.array(['+' in x['mol'] or '-' in x['mol'] for x in o])
for n,m in(('ground',g),('excited',~g),('hydride',hy),('non-hydride',~hy),('Lambda>0',pi),('Sigma',~pi),('triplet',trip),('ion',ion)): print('  ',n,m.sum(),'median %+.4f'%np.median(d[m]),sign_p(d[m]))
print('== R7'); o=[x for x in pickle.load(open('../work/r7_out.pkl','rb')) if x['half']=='A']
for c in('β−','β+','ε','α','n,γ','p,γ','d,p','d,t','p,n','p,t','t,p','3He,d','3He,t','t,α'):
    q=[x for x in o if x['cls']==c]; u={}
    for x in q: u.setdefault(x['item'],[]).append(x)
    m=[np.median([y['d'] for y in v]) for v in u.values()]; k,n,pv=sign_p(m); print('  %-5s items %d median %+.3f keV  + %d/%d p=%.2g'%(c,len(m),np.median(m),k,n,pv))
b=[x for x in o if x['cls'] in('β−','β+') and x['yr']]
for lo,hi in((1930,1960),(1960,1970),(1970,1980),(1980,1995),(1995,2021)):
    q=[x for x in b if lo<=x['yr']<hi]; print('  beta',lo,hi,len(q),np.median([x['d'] for x in q]),np.median([x['pull'] for x in q]),sign_p([x['d'] for x in q]))
q=[x for x in b]; sp('beta pull vs Q',[x['Q'] for x in q],[x['pull'] for x in q])
