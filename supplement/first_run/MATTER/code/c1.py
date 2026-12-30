"""C1: causality + passivity test of every published n(k) in refractiveindex.info."""
import os; os.environ['OMP_NUM_THREADS']='1'
import sys; sys.path.insert(0,'code')
from lib import half
import numpy as np,glob,re,pickle,collections
from scipy.optimize import nnls
from multiprocessing import Pool
B='raw/rii/refractiveindex.info-database-main/database/data/'
def formula(k,c,l):
    c=np.array(c,float); o=lambda i: c[i] if i<len(c) else 0.
    if k in('1','2'):
        e=1+o(0)
        for i in range(1,len(c),2): e=e+o(i)*l**2/(l**2-(o(i+1)**2 if k=='1' else o(i+1)))
        return np.sqrt(e)
    if k=='3':
        e=o(0)+0*l
        for i in range(1,len(c),2): e=e+o(i)*l**o(i+1)
        return np.sqrt(e)
    if k=='4':
        e=o(0)+o(1)*l**o(2)/(l**2-o(3)**o(4))+(o(5)*l**o(6)/(l**2-o(7)**o(8)) if len(c)>5 else 0)
        for i in range(9,len(c),2): e=e+o(i)*l**o(i+1)
        return np.sqrt(e)
    if k=='5':
        n=o(0)+0*l
        for i in range(1,len(c),2): n=n+o(i)*l**o(i+1)
        return n
    if k=='6':
        n=1+o(0)
        for i in range(1,len(c),2): n=n+o(i)/(o(i+1)-l**-2)
        return n
    if k=='8':
        r=o(0)+o(1)*l**2/(l**2-o(2))+o(3)*l**2; return np.sqrt((1+2*r)/(1-r))
    if k=='9': return np.sqrt(o(0)+o(1)/(l**2-o(2))+o(3)*(l-o(4))/((l-o(4))**2+o(5)))
    if k=='7':
        L=1/(l**2-0.028); return o(0)+o(1)*L+o(2)*L**2+o(3)*l**2+o(4)*l**4+o(5)*l**6
    return None
def load(f):
    t=open(f,encoding='utf-8',errors='replace').read()
    ref=re.search(r'REFERENCES:\s*\|?(.*?)(?=\nCOMMENTS|\nDATA|\nCONDITIONS)',t,re.S); com=re.search(r'COMMENTS:\s*\|?(.*?)(?=\nDATA|\nCONDITIONS|\nREF)',t,re.S)
    ref=re.sub(r'<[^>]*>','',ref.group(1)).strip()[:160] if ref else ''; com=re.sub(r'<[^>]*>','',com.group(1)).strip()[:240] if com else ''
    P=re.split(r'\n\s*- type:\s*',t[t.find('DATA:'):])[1:]
    n=None;kk=None;typ=None
    for p in P:
        ty=p.split('\n')[0].strip()
        if ty.startswith('tabulated') and 'n2' not in ty:
            m=re.search(r'data:\s*\|?\s*\n(.*)',p,re.S)
            rows=[]
            for l in m.group(1).split('\n'):
                q=l.split()
                if len(q)<2: continue
                try: rows.append([float(x) for x in q[:3]])
                except ValueError: break
            if not rows: continue
            w=min(len(r) for r in rows); a=np.array([r[:w] for r in rows])
            if ty=='tabulated nk' and w>=3: n=(a[:,0],a[:,1]); kk=(a[:,0],a[:,2]); typ='nk'
            elif ty=='tabulated n' and n is None: n=(a[:,0],a[:,1]); typ='n'
            elif ty=='tabulated k': kk=(a[:,0],a[:,1])
        elif ty.startswith('formula') and n is None:
            k=ty.split()[1]; r=re.search(r'wavelength_range:\s*([\d.eE+-]+)\s+([\d.eE+-]+)',p); c=re.search(r'coefficients:\s*(.*)',p)
            if not r or not c or k=='A': continue
            lo,hi=float(r.group(1)),float(r.group(2)); l=np.exp(np.linspace(np.log(lo),np.log(hi),90))
            with np.errstate(all='ignore'): v=formula(k,[float(x) for x in c.group(1).split()],l)
            if v is None: continue
            n=(l,v); typ='f'+k
    return n,kk,typ,ref,com
def analyse(f):
    try: n,kk,typ,ref,com=load(f)
    except Exception as e: return dict(f=f[len(B):],err=str(e))
    if n is None: return dict(f=f[len(B):],err='no n')
    l,v=n; ok=np.isfinite(l)&np.isfinite(v)&(l>0); l,v=l[ok],v[ok]
    o=np.argsort(l); l,v=l[o],v[o]; l,i=np.unique(l,return_index=True); v=v[i]
    if len(l)<8 or l[-1]/l[0]<1.15: return dict(f=f[len(B):],err='short')
    w=1/l[::-1]; nn=v[::-1]
    k=np.zeros_like(w)
    if kk is not None:
        a=np.argsort(kk[0]); k=np.interp(1/w,kk[0][a],kk[1][a],left=0,right=0)
    e1=nn**2-k**2; e2=2*nn*k; e2=np.maximum(e2,0)
    kmax=k.max()
    N=len(w); x=w*w
    idx=np.arange(N) if N<=160 else np.unique(np.linspace(0,N-1,160).astype(int))
    cut=max(1,int(0.03*len(idx))); idx=idx[cut:-cut]
    def window(wg,eg):
        W=np.zeros(len(idx)); u1,u2=wg[:-1],wg[1:]; Bq=(eg[1:]-eg[:-1])/(u2-u1); A=eg[:-1]-Bq*u1
        for j,i in enumerate(idx):
            w0=w[i]*(1+1e-9)
            def G(u):
                with np.errstate(all='ignore'): lm=np.log(np.abs(u-w0)); lp=np.log(u+w0)
                lm=np.where(np.isfinite(lm),lm,-40.)
                return 0.5*A*(lm+lp)+Bq*(u+0.5*w0*(lm-lp))
            W[j]=2/np.pi*np.sum(G(u2)-G(u1))
        return W
    W=np.zeros(len(idx)); sd=np.zeros(len(idx))
    if kmax>1e-4:
        W=window(w,e2)
        if N>=12:
            q=np.unique(np.r_[0,np.arange(0,N,2),N-1]); sd=np.abs(window(w[q],e2[q])-W)/3
    X=x[idx]; Y=e1[idx]-W; nI=nn[idx]
    xl,xh=x[0],x[-1]
    # poles outside the window
    lo=xl*(1-np.r_[np.geomspace(1e-4,0.9,45),1-1e-3,1-1e-6]); hi=xh*(1+np.r_[np.geomspace(1e-4,1,45),np.geomspace(1.2,1e5,40)])
    y=np.r_[lo,hi]
    M=1/(y[None,:]-X[:,None]); sc=np.abs(M).max(0); M=M/sc
    M=np.c_[M,np.ones(len(X))]
    absN=np.sqrt(nn**2+k**2)[idx]; wt=1/(2*np.maximum(absN,0.05))   # -> error of the complex index
    try: c,rn=nnls(M*wt[:,None],(Y-1)*wt,maxiter=6000)
    except Exception as e: return dict(f=f[len(B):],err='nnls '+str(e))
    dn=(Y-1-M@c)*wt
    # smoothness noise of table
    if typ[0]=='f': s=0.001
    else:
        z=nn[idx]; t=np.log(w[idx]); 
        r=[]
        for q in range(1,len(z)-2):
            a=np.polyfit(np.r_[t[q-1],t[q+1],t[q+2]],np.r_[z[q-1],z[q+1],z[q+2]],2); r.append(z[q]-np.polyval(a,t[q]))
        s=1.4826*np.median(np.abs(r))/1.5 if r else 0.
    rel=np.abs(dn)/np.maximum(absN,0.05); se=np.hypot(sd*wt,s); j=np.argmax(np.abs(dn)-2*se)
    # falling index where no k is given
    return dict(f=f[len(B):],typ=typ,n=len(l),lmin=l[0],lmax=l[-1],kmax=kmax,hask=kk is not None,rms=np.sqrt(np.mean(dn**2)),mx=np.abs(dn[j]),rel=rel[j],relrms=np.sqrt(np.mean(rel**2)),se=se[j],sdmed=np.median(sd*wt),kj=k[idx][j],nj=nI[j],dnj=dn[j],lj=1/w[idx][j],noise=s,nmed=np.median(nn),ref=ref,com=com,lam=(1/w[idx]).tolist(),dn=dn.tolist())
if __name__=='__main__':
    fs=sorted(glob.glob(B+'**/*.yml',recursive=True)); fs=[f for f in fs if '/n2/' not in f and 'about' not in f]
    with Pool(14) as p: R=p.map(analyse,fs,chunksize=10)
    pickle.dump(R,open('data/c1_rows.pkl','wb')); print('files',len(fs),'done',sum('err' not in r for r in R),collections.Counter(r['err'][:20] for r in R if 'err' in r).most_common(6))
