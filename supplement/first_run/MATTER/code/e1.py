"""E1: static compressibility from rho(p) against sound + expansion + heat capacity."""
import sys; sys.path.insert(0,'code')
from lib import *
from scipy.optimize import least_squares
BAD=('calcul','Derived','Acoustic','acoustic','derived','ltrason')
P0=101.325
def group(prop,nc=1,phase='Liquid'):
    g=collections.defaultdict(list)
    for d in datasets(prop,nc,phase): g[(d['key'],d['doi'],(d['method'] or '').split(':')[0])].append(d)
    return g
def tait_fit(T,p,r):
    Tm=T.mean(); t=(T-Tm)/50.; pm=p/1000.
    nT=len(set(np.round(T,0)))
    lo=pm<1.5
    ro=np.median(r[lo]) if lo.sum() else r.min()
    dq=2 if nT>=4 else (1 if nT>=2 else 0)
    def model(x):
        r0=sum(x[k]*t**k for k in range(dq+1)); B=sum(x[dq+1+k]*t**k for k in range(dq+1)); C=x[2*dq+2]
        B=np.maximum(B,5.)
        return r0/(1-C*np.log((B+pm)/(B+0.101325)))
    x0=[ro]+[-0.05*ro]*(dq>0)+[0]*(dq>1)+[120.]+[-40]*(dq>0)+[3]*(dq>1)+[0.088]
    freeC=np.ptp(pm)>=25
    lb=[-np.inf]*(2*dq+2)+[0.05 if freeC else 0.0879]; ub=[np.inf]*(2*dq+2)+[0.15 if freeC else 0.0881]
    x0[-1]=0.088
    def f(x): return (model(x)-r)/ro*1e4
    s=least_squares(f,x0,bounds=(lb,ub),x_scale=np.maximum(np.abs(x0),1e-2),loss='soft_l1',f_scale=1.0,max_nfev=400)
    J=s.jac; dof=max(1,len(r)-len(x0)); rms=np.sqrt(np.median(s.fun**2)*2.2)*1e-4
    try: cov=np.linalg.pinv(J.T@J)*max(rms*1e4,0.05)**2
    except Exception: cov=None
    def kT(T0,x=s.x):
        tt=(T0-Tm)/50.; B=sum(x[dq+1+k]*tt**k for k in range(dq+1)); return x[-1]/(B+0.101325)  # 1/MPa
    def rho0(T0,x=s.x): tt=(T0-Tm)/50.; return sum(x[k]*tt**k for k in range(dq+1))
    def err(T0):
        g=np.array([(kT(T0,s.x+dx)-kT(T0,s.x-dx))/2 for dx in np.diag(np.maximum(np.abs(s.x)*1e-4,1e-6))])/np.maximum(np.abs(s.x)*1e-4,1e-6)
        return float(np.sqrt(max(g@cov@g,0)))
    return kT,rho0,err,rms,dq,s.x
def main():
    # pooled low-pressure density -> rho0(T), alpha(T)
    lowr=collections.defaultdict(list); hp={}
    gg=group('Mass density, kg/m3')
    for (k,doi,m),ds in gg.items():
        if any(b in m for b in BAD): continue
        X=[TP(d) for d in ds]; T,p,v,u=[np.concatenate([x[i] for x in X]) for i in range(4)]
        ok=np.isfinite(T)&np.isfinite(v)&np.isfinite(p)&(v>200); T,p,v,u=T[ok],p[ok],v[ok],u[ok]
        lo=(p<700)
        if lo.sum()>=3 and np.ptp(T[lo])>=9: lowr[k].append((T[lo],v[lo],doi,m))
        if len(set(np.round(p/1000,1)))>=4 and np.ptp(p)>=8000 and len(v)>=6:
            hp[(k,doi,m)]=(T,p,v,u,ds[0])
    print('hp groups',len(hp),'low',len(lowr))
    w=collections.defaultdict(list)
    for (k,doi,m),ds in group('Speed of sound, m/s').items():
        X=[TP(d) for d in ds]; T,p,v,u=[np.concatenate([x[i] for x in X]) for i in range(4)]
        ok=np.isfinite(T)&(p<700)&(v>300)&(v<4000)
        if ok.sum(): w[k].append((T[ok],v[ok],u[ok],doi,m,ds[0]))
    visc=collections.defaultdict(list)
    for d in datasets('Viscosity, Pa*s',1,'Liquid'):
        T,p,v,u=TP(d); ok=np.isfinite(T)&(p<700)&(v>0)
        if ok.sum(): visc[d['key']].append((T[ok],v[ok]))
    def alpha(k,T0):
        al=[];ro=[]
        for T,v,doi,m in lowr.get(k,[]):
            if T.min()-6<=T0<=T.max()+6:
                deg=2 if len(set(np.round(T)))>=5 and np.ptp(T)>=25 else 1
                if deg==1 and abs(T0-T.mean())>15: continue
                c=np.polyfit(T-T0,v,deg)
                res=v-np.polyval(c,T-T0)
                if np.std(res)/v.mean()>2e-3: continue
                al.append(-c[-2]/c[-1]); ro.append(c[-1])
        if not al: return None
        return np.median(al),(mad(al) if len(al)>2 else 0.02*np.median(al)),np.median(ro),(mad(ro) if len(ro)>2 else np.nan),len(al)
    def eta(k,T0):
        z=[]
        for T,v in visc.get(k,[]):
            if T.min()-12<=T0<=T.max()+12:
                o=np.argsort(T); T,v=T[o],v[o]
                if len(T)>2 and np.ptp(T)>5: z.append(np.polyval(np.polyfit(1/T-1/T0,np.log(v),1 if len(T)<6 else 2),0))
                else: z.append(np.log(v[np.argmin(abs(T-T0))]))
        return np.median(z)/np.log(10) if z else np.nan
    rows=[]
    for (k,doi,m),(T,p,v,u,d) in hp.items():
        if k not in w: continue
        try: kT,rho0,err,rms,dq,x=tait_fit(T,p,v)
        except Exception as e: print('fit fail',d['name'],doi,e); continue
        for (Tw,vw,uw,doiw,mw,dw) in w[k]:
            Ts=[t for t in sorted(set(np.round(Tw,2))) if T.min()-1.5<=t<=T.max()+1.5]
            if dq==0: Ts=[t for t in Ts if abs(t-T.mean())<1.5]
            for t in Ts:
                a=alpha(k,t); c=cp_at(k,t)
                if a is None: continue
                ww=np.median(vw[abs(Tw-t)<0.02]); uu=np.nanmedian(uw[abs(Tw-t)<0.02])/2 if np.isfinite(uw[abs(Tw-t)<0.02]).any() else 1.
                M=mass(d['formula'])/1000.
                ks=1/(a[2]*ww**2)*1e6
                ka=kT(t); e=err(t)
                th=t*a[0]**2/(a[2]*c[0]/M)*1e6 if c else np.nan
                kb=ks+th
                sb=np.hypot(2*uu/ww*ks, th*np.hypot(2*a[1]/a[0],0.02 if not c or not np.isfinite(c[1]) else max(0.01,c[1]/c[0])))
                rows.append(dict(key=k,name=d['name'],formula=d['formula'],T=t,doi_r=doi,meth_r=m,auth_r=d['author'],year_r=d['year'],doi_w=doiw,meth_w=mw,auth_w=dw['author'],year_w=dw['year'],kTstat=ka,ekT=e,rms=rms,pspan=np.ptp(p)/1000,npt=len(v),C=x[-1],kS=ks,th=th,kTsound=kb,ekb=sb,delta=np.log(ka/kb) if c else np.nan,w=ww,rho=a[2],alpha=a[0],cp=c[0] if c else np.nan,ncp=c[2] if c else 0,logeta=eta(k,t),M=M*1000,samepaper=doi==doiw,rho_dev=np.log(rho0(t)/a[2])))
    pickle.dump(rows,open('data/e1_rows.pkl','wb')); print('pairs',len(rows),'objects',len(set(r['key'] for r in rows)),'with cp',len(set(r['key'] for r in rows if np.isfinite(r['delta']))))
if __name__=='__main__': main()
