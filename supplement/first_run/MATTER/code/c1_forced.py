"""Smallest absorption inside the window that rescues causality for sets published without k (linear programme)."""
import sys; sys.path.insert(0,'code')
import numpy as np, c1
from scipy.optimize import linprog
def forced(f,tol=0.002,minimise='area'):
    n,kk,typ,ref,com=c1.load(c1.B+f); l,v=n; w=1/l[::-1]; nn=v[::-1]; q=np.unique(np.linspace(0,len(w)-1,110).astype(int)); w,nn=w[q],nn[q]; x=w*w
    idx=np.arange(3,len(w)-3); X=x[idx]
    lo=x[0]*(1-np.r_[np.geomspace(1e-4,0.9,40),1-1e-3]); hi=x[-1]*(1+np.r_[np.geomspace(1e-4,1,45),np.geomspace(1.2,1e5,40)]); y=np.r_[lo,hi]
    M=1/(y[None,:]-X[:,None]); sc=np.abs(M).max(0); M=np.c_[M/sc,np.ones(len(X))]
    # in-window triangular basis
    N=len(w); H=np.zeros((len(idx),N))
    for j in range(N):
        e=np.zeros(N); e[j]=1
        a=max(0,j-1); b=min(N-1,j+1)
        for s in range(a,b):
            u1,u2=w[s],w[s+1]; Bq=(e[s+1]-e[s])/(u2-u1); A=e[s]-Bq*u1
            w0=w[idx]*(1+1e-9)
            G=lambda u:0.5*A*(np.where(np.abs(u-w0)>1e-7*w0,np.log(np.abs(u-w0)+1e-300),-40.)+np.log(u+w0))+Bq*(u+0.5*w0*(np.where(np.abs(u-w0)>1e-7*w0,np.log(np.abs(u-w0)+1e-300),-40.)-np.log(u+w0)))
            H[:,j]+=2/np.pi*(G(u2)-G(u1))
    F=np.c_[M,H]; Y=nn[idx]**2-1; T=2*nn[idx]*tol
    dw=np.gradient(w); c=np.r_[np.zeros(M.shape[1]),dw]
    if minimise=='peak':
        F2=np.c_[F,np.zeros(len(X))]; Au=np.r_[F2,-F2]; bu=np.r_[Y+T,-(Y-T)]
        P=np.zeros((N,F2.shape[1])); P[np.arange(N),M.shape[1]+np.arange(N)]=1/(2*nn); P[:,-1]=-1
        r=linprog(np.r_[np.zeros(F.shape[1]),1.],A_ub=np.r_[Au,P],b_ub=np.r_[bu,np.zeros(N)],bounds=(0,None),method='highs')
    else: r=linprog(c,A_ub=np.r_[F,-F],b_ub=np.r_[Y+T,-(Y-T)],bounds=(0,None),method='highs')
    if r.status!=0: return None
    e2=r.x[M.shape[1]:M.shape[1]+N]; return r.fun,1/w,e2/(2*nn),nn,ref
if __name__=='__main__':
    for f in ('main/MoS2/nk/Ermolaev-e.yml','main/MoS2/nk/Zotev-e.yml','main/MoS2/nk/Munkhbat-e.yml','main/WS2/nk/Vyshnevyy-e.yml','main/WS2/nk/Munkhbat-e.yml','main/WSe2/nk/Munkhbat-e.yml','main/WSe2/nk/Ushkov-e.yml','main/MoSe2/nk/Munkhbat-e.yml','main/MoSe2/nk/Pruszynska-Karbownik-e.yml','main/GeS2/nk/Slavich-gamma.yml','main/BN/nk/Grudinin-o.yml','main/C/nk/Song-cHOPG-e.yml','main/C/nk/Song-sHOPG-e.yml'):
        try:
            for tol in (0.002,0.01):
                a=forced(f,tol); p=forced(f,tol,'peak')
                if a is None: print(f,tol,'infeasible'); continue
                l,k,n=a[1],a[2],a[3]; z=k>1e-4
                print('%-40s tol %.3f range %.3f-%.2f n(edge) %.2f n(1um) %.2f | min area solution: k peak %.3f at %.3f um, absorbing %.3f-%.3f um | smallest possible peak k %.3f'%(f[5:],tol,l.min(),l.max(),n[np.argmin(l)],np.interp(1.0,l[::-1],n[::-1]),k.max(),l[np.argmax(k)],l[z].min() if z.any() else 0,l[z].max() if z.any() else 0,p[0] if p else np.nan), '' if tol>0.002 else a[4][:80].replace('\n',' '))
        except FileNotFoundError: print(f,'missing')
