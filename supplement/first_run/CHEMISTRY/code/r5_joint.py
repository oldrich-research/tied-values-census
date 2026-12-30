"""R5c: one heat of fusion per crystal from ALL its freezing lines (neutral partners): H shared, melting point per paper, non-ideality per partner."""
from lib import *
from r5_liquidus import S,INFO,TM,TR,HF,hfus,med
BYI=collections.defaultdict(list)
for _k in S: BYI[_k[0]].append(_k)
def collect(i,xmin):
    out=[]
    for (a,j,doi) in BYI[i]:
        if is_ionic(j): continue
        q=np.array(S[(a,j,doi)]); pure=q[q[:,0]>=.99999]; Tm=None
        if len(pure): Tm=med(pure[:,1])
        else:
            t=[y for d,y,ph in TM.get(i,[]) if d==doi]; Tm=med(t) if t else None
        T0=Tm if Tm else (med([y for d,y,ph in TM[i]]) if TM.get(i) else None)
        if T0 is None: continue
        tr=[t for d,hh,t,ph in TR.get(i,[]) if t and t<T0-1]
        q=q[(q[:,0]>=xmin)&(q[:,0]<.9995)&(q[:,1]<T0+2)]
        if tr: q=q[q[:,1]>max(tr)-.5]
        if len(q)<3 or q[:,0].max()<.8: continue
        out.append((j,doi,q,T0,Tm is not None))
    return out
def joint(ser,sT=.35,sA=3.,sB=1.5):
    """linear model 1/T = 1/T0(paper) - b*(ln x) - c_k*u^2 - e_k*u^3, b=R/H, c=b*A, e=b*B; priors A~N(0,3), B~N(0,1.5); IRLS (Cauchy)"""
    dois=sorted({s[1] for s in ser}); nd=len(dois); ns=len(ser)
    T0=np.array([med([s[3] for s in ser if s[1]==d]) for d in dois]); known=np.array([any(s[4] for s in ser if s[1]==d) for d in dois])
    X=[];Y=[];W=[]
    for k,(j,doi,q,_,_) in enumerate(ser):
        u=1-q[:,0]; Z=np.zeros((len(q),nd+1+2*ns)); Z[:,dois.index(doi)]=1; Z[:,nd]=-np.log(q[:,0]); Z[:,nd+1+k]=-u**2; Z[:,nd+1+ns+k]=-u**3
        X.append(Z); Y.append(1/q[:,1]); W.append(q[:,1]**2/sT)
    X=np.vstack(X); Y=np.concatenate(Y); W=np.concatenate(W); n=len(Y)
    P0=np.zeros((nd,X.shape[1])); P0[:,:nd]=np.diag(T0**2/np.where(known,.3,1.5)); y0=T0/np.where(known,.3,1.5)
    b=R/18000.; w=np.ones(n)
    for it in range(40):
        PA=np.zeros((2*ns,X.shape[1])); PA[np.arange(ns),nd+1+np.arange(ns)]=1/(b*sA); PA[ns+np.arange(ns),nd+1+ns+np.arange(ns)]=1/(b*sB)
        A=np.vstack([X*(W*np.sqrt(w))[:,None],P0,PA]); y=np.concatenate([Y*W*np.sqrt(w),y0,np.zeros(2*ns)])
        c,_,_,_=np.linalg.lstsq(A,y,rcond=None); r=(Y-X@c)*W; w=1/(1+(r/2.5)**2); bn=max(c[nd],R/3e5)
        if abs(bn-b)<1e-7*b: break
        b=bn
    cov=np.linalg.pinv(A.T@A); chi=float((w*r*r).sum()/max(n-ns,1)); return R/b,float(np.sqrt(cov[nd,nd]*max(chi,1))/b),chi,n
def run(xmin=.7,ids=None,verbose=False):
    rows=[]
    for i in sorted(BYI):
        if ids and i not in ids: continue
        ser=collect(i,xmin)
        if len({s[0] for s in ser})<2: continue
        H,sl,chi,n=joint(ser)
        jk=[]
        if len(ser)>=3:
            for q in range(len(ser)): jk.append(np.log(joint([s for m,s in enumerate(ser) if m!=q])[0]))
            m=len(jk); sj=float(np.sqrt((m-1)/m*np.sum((np.array(jk)-np.mean(jk))**2)))
        else: sj=np.nan
        s=max(sl,0 if np.isnan(sj) else sj); h=hfus(i); Tm=med([x[3] for x in ser])
        rows.append([i,CMP[i][0],half(i),'ion' if is_ionic(i) else 'mol',len(ser),len({x[1] for x in ser}),n,Tm,H/1000,s*H/1000,sl,sj,chi,H/Tm/R,h[0] if h else None,h[1] if h else None,h[2] if h else 0,h[0]*1000/Tm/R if h else None,float(np.log(H/1000/h[0])) if h else None,float(np.hypot(s,h[1]/h[0])) if h else None,';'.join(sorted({x[1] for x in ser})),';'.join(d for d,_ in h[3]) if h else ''])
    return rows
COLS='key crystal half class n_lines n_papers n_points Tm H_lines s_H s_ln_fit s_ln_jack chi2 S_lines_over_R H_cal s_Hcal n_cal S_cal_over_R d s doi_lines doi_cal'.split()
if __name__=='__main__':
    rows=run(); tsv('R5_joint.tsv',COLS,rows,'H_lines = heat of fusion (kJ/mol) forced by all freezing lines of the crystal with neutral partners, x>=0.7; H_cal = calorimetric; d=ln(H_lines/H_cal)')
    w=[r for r in rows if r[18] is not None]; print(len(rows),'crystals with >=2 lines;',len(w),'with calorimetric value')
    d=np.array([r[18] for r in w]); s=np.array([r[19] for r in w]); S_,f=summary(d,s,'R5 joint')
    for c in ('mol','ion'):
        m=np.array([r[3]==c for r in w]); summary(d[m],s[m],'  '+c)
    for r in sorted(w,key=lambda r:-abs(r[18])/r[19])[:60]: print(f"{r[1][:46]:46s} {r[2]} {r[3]} lines={r[4]} papers={r[5]} Tm={r[7]:.1f} Hlines={r[8]:.1f}±{r[9]:.1f} Hcal={r[14]:.1f}±{r[15]:.1f}(n{r[16]}) d={r[18]:+.2f} s={r[19]:.2f} S/R={r[13]:.1f} vs {r[17]:.1f}")
