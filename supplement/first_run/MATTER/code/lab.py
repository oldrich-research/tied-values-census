"""P1: does the E1 deviation belong to the laboratory? lab = senior (last) author; random-effects + permutation; A predicts B."""
import sys; sys.path.insert(0,'code')
from lib import *
import e1_sum
AU=pickle.load(open('data/authors.pkl','rb'))
o=e1_sum.objs(e1_sum.rows)
rec=[]
for x in o:
    for p in x['per']:
        if p[1]>0.05 or abs(p[0])>0.12: continue
        a=AU.get(p[3][0],([p[4]],))[0]; rec.append((a[-1] if a else p[4],x['key'],x['name'],p[0],p[1],p[3][0],p[7],p[3][1],a[0] if a else ''))
labs=collections.defaultdict(list)
for r in rec: labs[r[0]].append(r)
def stats(rec):
    L=collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rec: L[r[0]][r[1]].append(r[3])
    G=[[np.median(v) for v in d.values()] for d in L.values()]; G=[g for g in G if len(g)>=3]
    allv=np.concatenate(G); N=len(allv); k=len(G); gm=allv.mean()
    ssb=sum(len(g)*(np.mean(g)-gm)**2 for g in G); ssw=sum(((np.array(g)-np.mean(g))**2).sum() for g in G)
    return (ssb/(k-1))/(ssw/(N-k)),k,N,np.sqrt(ssw/(N-k)),np.sqrt(max(0,(ssb/(k-1)-ssw/(N-k))/(N/k)))
if __name__=='__main__':
    print('density papers',len(rec),'labs',len(labs))
    rng=np.random.default_rng(1)
    for h in ('A','B','AB'):
        R=[r for r in rec if h=='AB' or half(r[1])==h]; F=stats(R)
        # permutation of lab labels over (paper) records
        lab=[r[0] for r in R]; n=0; Fs=[]
        for i in range(2000):
            q=rng.permutation(len(R)); R2=[(lab[q[j]],)+R[j][1:] for j in range(len(R))]
            try: Fs.append(stats(R2)[0])
            except Exception: pass
        print(h,'F=%.2f labs %d N %d within %.4f between %.4f  p=%.4f'%(*F,np.mean(np.array(Fs)>=F[0])))
    # A predicts B
    X=[]
    for l,rs in labs.items():
        a=[r[3] for r in rs if half(r[1])=='A']; b=[r[3] for r in rs if half(r[1])=='B']
        if len(set(r[1] for r in rs if half(r[1])=='A'))>=2 and len(set(r[1] for r in rs if half(r[1])=='B'))>=2: X.append((l,np.median(a),np.median(b),len(a),len(b)))
    from scipy import stats as st
    for x in sorted(X,key=lambda x:x[1]): print('%-34s A %+.4f (%d) B %+.4f (%d)'%(x[0],x[1],x[3],x[2],x[4]))
    A=np.array([x[1] for x in X]);B=np.array([x[2] for x in X]); print('n labs',len(X),'pearson',st.pearsonr(A,B),'spearman',st.spearmanr(A,B))
    print('--- laboratories with >=4 liquids')
    for l,rs in sorted(labs.items(),key=lambda z:np.median([r[3] for r in z[1]])):
        ks=collections.defaultdict(list)
        for r in rs: ks[r[2]].append(r[3])
        if len(ks)>=4:
            v=[np.median(q) for q in ks.values()]; print('%-34s n=%2d med %+.4f mad %.4f  t=%.1f  %s'%(l,len(v),np.median(v),mad(v),np.mean(v)/(np.std(v,ddof=1)/np.sqrt(len(v))),', '.join('%s%+.3f'%(k[:14],np.median(q)) for k,q in ks.items())[:260]))
