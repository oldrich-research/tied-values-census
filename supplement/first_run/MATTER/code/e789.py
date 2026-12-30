import sys; sys.path.insert(0,'code')
from lib import *
from e1 import group,tait_fit,BAD
from scipy.optimize import least_squares
def e7():
    """(dcp/dp)_T vs -T d2v/dT2: compare cp(p2)-cp(p1) with integral from density surface."""
    dens={}
    G=group('Mass density, kg/m3')
    cps=group('Molar heat capacity at constant pressure, J/K/mol')
    rows=[]
    keys=set()
    CP=[]
    for (k,doi,m),ds in cps.items():
        X=[TP(d) for d in ds]; T,p,v,u=[np.concatenate([x[i] for x in X]) for i in range(4)]
        ok=np.isfinite(T)&np.isfinite(p)&(v>0); T,p,v=T[ok],p[ok],v[ok]
        if len(T)<6 or np.ptp(p)<10000 or len(set(np.round(p/1000)))<3: continue
        CP.append((k,doi,m,T,p,v,ds[0])); keys.add(k)
    HD=collections.defaultdict(list)
    for (k,doi,m),ds in G.items():
        if k not in keys or any(b in m for b in BAD): continue
        X=[TP(d) for d in ds]; T,p,v,u=[np.concatenate([x[i] for x in X]) for i in range(4)]
        ok=np.isfinite(T)&np.isfinite(p)&(v>200); T,p,v=T[ok],p[ok],v[ok]
        if len(set(np.round(p/1000)))<4 or np.ptp(p)<10000 or len(set(np.round(T)))<4 or np.ptp(T)<30: continue
        HD[k].append((doi,m,T,p,v,ds[0]['author']))
    print('E7 cp(p) sets',len(CP),'objects',len(keys),'with density surface',len(set(HD)&keys))
    for k,doi,m,T,p,v,d in CP:
        M=mass(d['formula'])/1000
        for (doir,mr,Tr,pr,rr,ar) in HD.get(k,[]):
            # polynomial surface of ln v in T (cubic) and Tait-like p
            t=(Tr-Tr.mean())/50; q=pr/1e5
            A=np.stack([np.ones_like(t),t,t**2,t**3 if len(set(np.round(Tr)))>=6 else 0*t,q,q*t,q*t*t,q**2,q**2*t,q**3],1)
            y=np.log(1/rr); w=np.ones(len(y))
            if len(y)<14: continue
            for i in range(5):
                c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; r=y-A@c; s=max(mad(r),2e-6); w=np.sqrt(1/np.maximum(1,abs(r)/(2*s)))
            try: cov=np.linalg.pinv((A*w[:,None]).T@(A*w[:,None]))*s*s
            except Exception: continue
            for T0 in sorted(set(np.round(T,0))):
                if not Tr.min()-1<=T0<=Tr.max()+1: continue
                z=abs(T-T0)<1.
                pp,cc=p[z],v[z]
                if len(pp)<3 or np.ptp(pp)<10000: continue
                sl=np.polyfit(pp/1e5,cc,1); ecc=np.std(cc-np.polyval(sl,pp/1e5))/np.std(pp/1e5)/np.sqrt(len(pp))
                x=(T0-Tr.mean())/50; q0=pp.mean()/1e5
                lv=np.array([1,x,x*x,x**3,q0,q0*x,q0*x*x,q0**2,q0**2*x,q0**3]); 
                g1=np.array([0,1,2*x,3*x*x,0,q0,2*q0*x,0,q0**2,0])/50; g2=np.array([0,0,2,6*x,0,0,2*q0,0,0,0])/2500
                V=np.exp(lv@c); a=g1@c; b=g2@c; d2=V*(b+a*a); ed=V*np.sqrt(g2@cov@g2)
                dcp=-T0*d2*M*1e8  # J/K/mol per 1e5 kPa=1e8 Pa
                kT=-(np.array([0,0,0,0,1,x,x*x,2*q0,2*q0*x,3*q0*q0])@c)  # per 100 MPa
                rows.append(dict(key=k,name=d['name'],formula=d['formula'],doi_c=doi,auth_c=d['author'],meth_c=m,doi_r=doir,meth_r=mr,auth_r=ar,T=T0,cp=cc.mean(),slope=sl[0]/cc.mean(),eslope=ecc/cc.mean(),forced=dcp/cc.mean(),eforced=T0*ed*M*1e8/cc.mean(),npt=len(pp),span=np.ptp(pp)/1000,Trange=np.ptp(Tr),kT=kT,alpha=a,pmax=pp.max()/1000,pmin=pp.min()/1000,cps=list(zip(pp.tolist(),cc.tolist()))))
    pickle.dump(rows,open('data/e7_rows.pkl','wb')); print('rows',len(rows),'objects',len({r['key'] for r in rows}))
def e8():
    rows=[]
    lam=collections.defaultdict(list)
    for ph in ('Liquid',):
        for d in datasets('Thermal conductivity, W/m/K',1,ph):
            T,p,v,u=TP(d); ok=np.isfinite(T)&(p<5000)&(v>0)
            if ok.sum(): lam[d['key']].append((T[ok],v[ok],u[ok],d))
    rho=collections.defaultdict(list)
    for d in datasets('Mass density, kg/m3',1,'Liquid'):
        T,p,v,u=TP(d); ok=np.isfinite(T)&(p<5000)&(v>200)
        if ok.sum(): rho[d['key']].append((T[ok],v[ok]))
    def interp(L,t,ext=6):
        o=[]
        for q in L:
            T,v=q[0],q[1]
            if T.min()-ext<=t<=T.max()+ext:
                if np.ptp(T)>4 and len(T)>2: o.append(np.polyval(np.polyfit(T-t,v,1 if len(T)<6 else 2),0))
                else: o.append(v[np.argmin(abs(T-t))])
        return o
    for d in datasets('Thermal diffusivity, m2/s',1,'Liquid'):
        T,p,v,u=TP(d); k=d['key']; M=mass(d['formula'])/1000
        for t,pp,a,ua in zip(T,p,v,u):
            if pp>5000: continue
            r=interp(rho.get(k,[]),t); c=cp_at(k,t,ext=15)
            L=[(q,interp([q],t)) for q in lam.get(k,[])]
            L=[(q,z[0]) for q,z in L if z]
            if not r or not c: continue
            for q,l in L:
                rows.append(dict(key=k,name=d['name'],formula=d['formula'],T=t,a=a,ua=ua,lam=l,rho=np.median(r),cp=c[0],doi_a=d['doi'],meth_a=d['method'],auth_a=d['author'],doi_l=q[3]['doi'],meth_l=q[3]['method'],auth_l=q[3]['author'],delta=np.log(a*np.median(r)*c[0]/M/l),sig=np.hypot((ua or 0.05*a)/2/a,0.02)))
    pickle.dump(rows,open('data/e8_rows.pkl','wb')); print('E8 rows',len(rows),'objects',len({r['key'] for r in rows}))
def molefrac(dd,ks,Ms):
    kx=key(dd,'Mole fraction|')
    if kx:
        c=kx.split('|')[1]; return (dd[kx] if c==ks[0] else 1-dd[kx]) if c in ks else None
    kx=key(dd,'Mass fraction|')
    if kx:
        c=kx.split('|')[1]
        if c not in ks: return None
        w=dd[kx] if c==ks[0] else 1-dd[kx]; n0=w/Ms[0]; n1=(1-w)/Ms[1]; return n0/(n0+n1)
    kx=key(dd,'Molality, mol/kg|')
    if kx:
        c=kx.split('|')[1]
        if c not in ks: return None
        i=ks.index(c); m=dd[kx]; x=m/(m+1000/Ms[1-i]); return x if i==0 else 1-x
def e9():
    he=collections.defaultdict(list)
    for d in datasets('Excess molar enthalpy (molar enthalpy of mixing), kJ/mol',2,'Liquid'):
        ks=d['key'].split('+'); f=d['formula'].split('+')
        if len(ks)!=2: continue
        Ms=[mass(q) for q in f]
        for dd,v,u in d['pts']:
            x=molefrac(dd,ks,Ms); kt=key(dd,'Temperature, K'); pk=key(dd,'Pressure, kPa')
            if x is None or not kt or (pk and dd[pk]>2500): continue
            he[(d['key'],d['doi'])].append((x,dd[kt],v*1000,(u or 0)*1000,d['name'],d['author']))
    cpm=collections.defaultdict(list)
    for d in datasets('Molar heat capacity at constant pressure, J/K/mol',2,'Liquid'):
        ks=d['key'].split('+'); f=d['formula'].split('+')
        if len(ks)!=2: continue
        Ms=[mass(q) for q in f]
        for dd,v,u in d['pts']:
            x=molefrac(dd,ks,Ms); kt=key(dd,'Temperature, K'); pk=key(dd,'Pressure, kPa')
            if x is None or not kt or (pk and dd[pk]>2500): continue
            cpm[(d['key'],d['doi'])].append((x,dd[kt],v,u or 0,d['name'],d['author']))
    exc=collections.defaultdict(list)
    def rk(x,y,n):
        A=np.stack([x*(1-x)*(2*x-1)**i for i in range(n)],1); c=np.linalg.lstsq(A,y,rcond=None)[0]; return c,np.std(y-A@c)
    H={}
    for (k,doi),P in he.items():
        P0=P; a=np.array([q[:4] for q in P]); 
        for t in set(np.round(a[:,1],0)):
            z=abs(a[:,1]-t)<0.7
            zz=z&(a[:,0]>0.02)&(a[:,0]<0.98)
            if zz.sum()<4 or not (a[zz,0].min()<0.42 and a[zz,0].max()>0.58): continue
            c,s=rk(a[zz,0],a[zz,2],min(4,zz.sum()-1)); H.setdefault(k,[]).append((t,c[0]/4,max(s,0.01*abs(c[0]/4),1.),doi,P[0][4],P[0][5]))
    C={}
    for (k,doi),P in cpm.items():
        a=np.array([q[:4] for q in P]); ks=k.split('+')
        for t in set(np.round(a[:,1],0)):
            z=abs(a[:,1]-t)<0.7
            pure0=a[z&(a[:,0]>0.9995),2]; pure1=a[z&(a[:,0]<0.0005),2]
            if len(pure0) and len(pure1): c0,c1=np.median(pure0),np.median(pure1); own=1
            else:
                q0,q1=cp_at(ks[0],t),cp_at(ks[1],t)
                if not q0 or not q1: continue
                c0,c1=q0[0],q1[0]; own=0
            zz=z&(a[:,0]>0.02)&(a[:,0]<0.98)
            if zz.sum()<4 or not (a[zz,0].min()<0.42 and a[zz,0].max()>0.58): continue
            x=a[zz,0]; E=a[zz,2]-x*c0-(1-x)*c1; c,s=rk(x,E,min(4,zz.sum()-1))
            C.setdefault(k,[]).append((t,c[0]/4,s,doi,own,P[0][4],P[0][5],0.5*(c0+c1)))
    rows=[]
    for k in set(H)&set(C):
        h=sorted(H[k]); T=np.array([q[0] for q in h])
        if np.ptp(T)<9: continue
        # slope by weighted linear fit within papers, else across
        for doi in set(q[3] for q in h)|{'all'}:
            g=[q for q in h if doi=='all' or q[3]==doi]; TT=np.array([q[0] for q in g]); HH=np.array([q[1] for q in g]); ss=np.array([q[2] for q in g])
            if np.ptp(TT)<9: continue
            deg=1; A=np.stack([np.ones_like(TT),TT-TT.mean()],1); W=1/ss; c=np.linalg.lstsq(A*W[:,None],HH*W,rcond=None)[0]; cov=np.linalg.inv((A*W[:,None]).T@(A*W[:,None])); chi=max(1,np.sqrt(np.sum(((HH-A@c)*W)**2)/max(1,len(TT)-2))) if len(TT)>2 else 1.5
            sel=[q for q in C[k] if TT.min()-8<=q[0]<=TT.max()+8]
            if not sel: continue
            for dc in set(q[3] for q in sel):
                ce=[q for q in sel if q[3]==dc]
                rows.append(dict(key=k,name=g[0][4],doi_h=doi,auth_h=g[0][5],nT=len(TT),dHdT=c[1],e1=np.sqrt(cov[1,1])*chi,cpE=np.median([q[1] for q in ce]),e2=np.hypot(np.median([q[2] for q in ce]),0.003*ce[0][7]*(1 if ce[0][4] else 3)),doi_c=dc,auth_c=ce[0][6],own=ce[0][4],HE=np.mean(HH),T=TT.mean(),span=np.ptp(TT),cp=ce[0][7]))
    pickle.dump(rows,open('data/e9_rows.pkl','wb')); print('E9 HE systems',len(H),'cp',len(C),'both',len({r['key'] for r in rows}))
if __name__=='__main__':
    e7(); e8(); e9()
