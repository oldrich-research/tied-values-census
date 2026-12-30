"""Two-way robust fit: delta(lab, liquid) = L + O + noise; which liquids stay off zero after laboratories are taken out?"""
import sys; sys.path.insert(0,'code')
from lib import *
import e1_sum
from labname import labname,canon
o=e1_sum.objs(e1_sum.rows); rec=[]
for x in o:
    for p in x['per']:
        if p[1]<0.05 and abs(p[0])<0.15: rec.append((canon(labname(p[3][0])),x['name'],p[0],max(p[1],0.004),x['logeta']))
labs=sorted({r[0] for r in rec}); obs=sorted({r[1] for r in rec}); li={l:i for i,l in enumerate(labs)}; oi={q:i for i,q in enumerate(obs)}
y=np.array([r[2] for r in rec]); N=len(rec); w=np.ones(N); tl,to,s0=0.016,0.010,0.015
A=np.zeros((N,1+len(labs)+len(obs)))
for i,r in enumerate(rec): A[i,0]=1; A[i,1+li[r[0]]]=1; A[i,1+len(labs)+oi[r[1]]]=1
for it in range(40):
    W=w/s0**2; P=np.diag(np.r_[1e-6,np.full(len(labs),1/tl**2),np.full(len(obs),1/to**2)]); H=(A*W[:,None]).T@A+P; cov=np.linalg.inv(H); c=cov@((A*W[:,None]).T@y); r=y-A@c
    s0=np.clip(np.sqrt(np.sum(w*r*r)/max(1,N-np.trace(A@cov@(A*W[:,None]).T))),0.004,0.05); w=1/np.maximum(1,abs(r)/(2*s0))
    L=c[1:1+len(labs)]; O=c[1+len(labs):]; vl=np.diag(cov)[1:1+len(labs)]; vo=np.diag(cov)[1+len(labs):]
    tl=np.sqrt(np.mean(L**2+vl)); to=np.sqrt(np.mean(O**2+vo))
print('N',N,'labs',len(labs),'liquids',len(obs),'mean %.4f+-%.4f'%(c[0],cov[0,0]**.5),'sigma lab %.4f, sigma liquid %.4f, residual %.4f'%(tl,to,s0))
n=collections.Counter(r[1] for r in rec); nl=collections.Counter(r[0] for r in rec)
print('liquids strongest:'); 
for q in sorted(obs,key=lambda q:-abs(O[oi[q]])/vo[oi[q]]**.5)[:14]: print('   %-46s %+.4f +- %.4f (n %d)'%(q[:46],O[oi[q]],vo[oi[q]]**.5,n[q]))
print('labs strongest:')
for q in sorted(labs,key=lambda q:-abs(L[li[q]])/vl[li[q]]**.5)[:16]: print('   %-26s %+.4f +- %.4f (n %d)'%(q,L[li[q]],vl[li[q]]**.5,nl[q]))
