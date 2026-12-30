from common import *
from collections import defaultdict
import pickle
R=rd('../work/r10_rows.tsv'); S=defaultdict(lambda:defaultdict(dict))
for r in R: S[r['X']][(r['prod'],r['f'])].setdefault(r['ref'],(float(r['v']),float(r['e']),r['src'],r['pdgid']))
allo=[]
for X,E in S.items():
    # keep the 2-core
    ed=set(E)
    while True:
        ci=defaultdict(int);cj=defaultdict(int)
        for i,j in ed: ci[i]+=1;cj[j]+=1
        n={(i,j) for i,j in ed if ci[i]>1 and cj[j]>1}
        if n==ed: break
        ed=n
    if len(ed)<4: continue
    I=sorted({i for i,_ in ed});J=sorted({j for _,j in ed}); ed=sorted(ed)
    y=[];s=[];br=[]
    for e in ed:
        v=list(E[e].values()); m=wmean([np.log(a[0]) for a in v],[max(a[1]/a[0],.01) for a in v]); y.append(m[0]);s.append(m[1]);br.append((m[2],len(v)))
    y=np.array(y);s=np.array(s);A=np.zeros((len(ed),len(I)+len(J)))
    for k,(i,j) in enumerate(ed): A[k,I.index(i)]=1;A[k,len(I)+J.index(j)]=1
    def fit(mask):
        W=A[mask]/s[mask,None]; p,*_=np.linalg.lstsq(W,y[mask]/s[mask],rcond=None); C=np.linalg.pinv(W.T@W); return p,C
    p,C=fit(np.ones(len(ed),bool)); chi=(((y-A@p)/s)**2).sum(); rk=np.linalg.matrix_rank(A); nd=len(ed)-rk
    if nd<1: continue
    print(f'== {X}: productions {len(I)}, final states {len(J)}, elements {len(ed)}, dof {nd}, chi2 {chi:.1f}')
    for k,e in enumerate(ed):
        mk=np.ones(len(ed),bool);mk[k]=False
        # connected?
        if np.linalg.matrix_rank(A[mk])<rk: continue
        q,Cq=fit(mk); pr=A[k]@q; sp=(A[k]@Cq@A[k])**.5; d=y[k]-pr; pl=d/(s[k]**2+sp**2)**.5
        allo.append(dict(X=X,prod=e[0],f=e[1],d=d,pull=pl,sig=(s[k]**2+sp**2)**.5,val=np.exp(y[k]),s=s[k],pred=np.exp(pr),sp=sp,n=br[k][1],refs=list(E[e]),half=half(X+e[1])))
    for o in sorted([o for o in allo if o['X']==X],key=lambda o:-abs(o['pull']))[:7]:
        print('   %-38s | %-34s meas %.3g(%.0f%%) others force %.3g(%.0f%%) ratio %.2f pull %+.1f n=%d %s'%(o['prod'][:38],o['f'][:34],o['val'],100*o['s'],o['pred'],100*o['sp'],np.exp(o['d']),o['pull'],o['n'],[r.strip() for r in o['refs']][:5]))
summary('rank one all',[o['d'] for o in allo],[o['pull'] for o in allo])
pickle.dump(allo,open('../work/r10_out.pkl','wb'))
