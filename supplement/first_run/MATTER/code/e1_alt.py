"""Robustness of P1: same densities, only p <= 45 MPa, and a different equation (ln rho cubic in p with T-dependent coefficients)."""
import os; os.environ['OMP_NUM_THREADS']='1'
import sys; sys.path.insert(0,'code')
from lib import *
import e1,e1_sum
from labname import labname,canon
from multiprocessing import Pool
rows=e1_sum.rows
want=collections.defaultdict(list)
for r in rows: want[(r['key'],r['doi_r'],r['meth_r'])].append(r)
def job(a):
    q,T,p,v,ts=a; out={}
    z=(p<=45500); 
    if len(set(np.round(p[z]/1000,1)))>=4 and np.ptp(p[z])>=8000:
        try: kT,rho0,err,rms,dq,x=e1.tait_fit(T[z],p[z],v[z]); out['short']={t:(kT(t),err(t)) for t in ts}
        except Exception: pass
    # polynomial
    t0=T.mean(); t=(T-t0)/50; P=p/1e5; nT=min(3,len(set(np.round(T)))); nP=4 if np.ptp(p)>=50000 and len(set(np.round(p/1000)))>=6 else 3
    X=np.stack([t**i*P**k for i in range(nT) for k in range(nP)],1); ex=[(i,k) for i in range(nT) for k in range(nP)]
    if len(v)>X.shape[1]+2:
        y=np.log(v); w=np.ones(len(y))
        for it in range(4):
            c=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]; r=y-X@c; s=mad(r)+1e-7; w=np.sqrt(1/np.maximum(1,abs(r)/(2*s)))
        p0=101.325/1e5; out['poly']={tt:(sum(cc*((tt-t0)/50)**i*k*p0**(k-1) for cc,(i,k) in zip(c,ex) if k)/100.,s) for tt in ts}
    return q,out
if __name__=='__main__':
    jobs=[]
    for (k,doi,m),ds in e1.group('Mass density, kg/m3').items():
        if (k,doi,m) not in want: continue
        X=[TP(d) for d in ds]; T,p,v,u=[np.concatenate([x[i] for x in X]) for i in range(4)]
        ok=np.isfinite(T)&np.isfinite(v)&np.isfinite(p)&(v>200); jobs.append(((k,doi,m),T[ok],p[ok],v[ok],sorted({r['T'] for r in want[(k,doi,m)]})))
    with Pool(12) as p: R=dict(p.imap_unordered(job,jobs))
    res={}
    for mode in ('full','short','poly'):
        rr=[]
        for q,v in want.items():
            for r in v:
                if mode=='full': kT=r['kTstat']
                else:
                    z=R.get(q,{}).get(mode)
                    if not z or r['T'] not in z: continue
                    kT=z[r['T']][0]
                    if not kT>0: continue
                s=dict(r); s['delta']=np.log(kT/r['kTsound']); s['kTstat']=kT; rr.append(s)
        o=e1_sum.objs(rr); L=collections.defaultdict(lambda: collections.defaultdict(list))
        for x in o:
            for p in x['per']:
                if abs(p[0])<0.15: L[canon(labname(p[3][0]))][x['key']].append(p[0])
        res[mode]={l:(np.median([np.median(a) for a in d.values()]),len(d),mad([np.median(a) for a in d.values()])) for l,d in L.items()}
        d=np.array([x['delta'] for x in o]); print(mode,'liquids',len(d),'median %.4f scatter %.4f'%(np.median(d),mad(d)))
    print('%-20s %5s %18s %18s %18s'%('lab','n','full Tait','p<45 MPa','polynomial'))
    for l in sorted(res['full'],key=lambda l:res['full'][l][0]):
        if res['full'][l][1]>=4: print('%-20s %5d '%(l,res['full'][l][1])+'  '.join('%+.4f (%.4f)'%(res[m][l][0],res[m][l][2]) if l in res[m] else '   -   ' for m in res))
    from scipy import stats
    for m in('short','poly'):
        c=[l for l in res['full'] if l in res[m] and res['full'][l][1]>=2 and res[m][l][1]>=2]; print(m,'lab medians vs full: n',len(c),stats.pearsonr([res['full'][l][0] for l in c],[res[m][l][0] for l in c]))
