"""Vapour pressure curves -> slope enthalpy at mean T (liquid and crystal)."""
import sys; sys.path.insert(0,'code')
from lib import *
A_EL=['C','H','N','O','F','S','Cl','Br','I','Si','P']
_reg={}
def cp_reg(phase):
    """atom-additive cp(298) fit"""
    if phase in _reg: return _reg[phase]
    X=[];y=[]
    seen={}
    phs=('Liquid',) if phase=='l' else ('Crystal','Crystal 1','Crystal 2')
    for ph in phs:
        for d in datasets('Molar heat capacity at constant pressure, J/K/mol',1,ph):
            T,p,v,u=TP(d); m=np.isfinite(T)
            if m.sum()>1 and T[m].min()<=300 and T[m].max()>=296:
                o=np.argsort(T[m]); seen.setdefault((d['key'],d['formula']),[]).append(np.interp(298.15,T[m][o],v[m][o]))
    for (k,f),v in seen.items():
        a=atoms(f)
        if any(e not in A_EL for e in a) : continue
        X.append([a[e] for e in A_EL]+[1]); y.append(np.median(v))
    X=np.array(X,float); y=np.array(y); w=1/y
    for it in range(6):
        c=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]; r=(X@c-y)/y; s=mad(r)+1e-3; w=1/y*(np.abs(r)<3*s)
    _reg[phase]=(c,s,len(y)); return _reg[phase]
def cp298(key,formula,phase):
    if phase=='l':
        c=cp_at(key,298.15,ext=40)
        if c: return c[0],'m'
    a=atoms(formula); c,s,n=cp_reg(phase)
    return float(np.dot(c,[a[e] for e in A_EL]+[1])),'e'
def curves(kind):
    """kind 'l' or 's' -> {(key,doi,method,phase):(T,p,formula,name,auth,year)}"""
    out=collections.defaultdict(lambda:[[],[],[]]); info={}
    phs=['Liquid','Metastable liquid'] if kind=='l' else None
    for d in datasets('Vapor or sublimation pressure, kPa',1,None if kind=='s' else None,'%iquid' if kind=='l' else 'Crystal%'):
        if d['pphase'] and 'crystal liquid' in d['pphase'].lower(): continue
        m=d['method'] or ''
        if 'hromatogr' in m or 'orrelat' in m or 'alcul' in m and 'knudsen' not in m or 'eriv' in m: continue
        ph=d['pphase'] or ''
        if kind=='l' and any('Crystal' in (x or '') for x in json.loads(d['phases'])): continue
        k=(d['key'],d['doi'],m.split(':')[0],ph if kind=='s' else 'l')
        for dd,v,u in d['pts']:
            kt=key(dd,'Temperature, K')
            if kt and v and v>0: out[k][0].append(dd[kt]); out[k][1].append(v*1000); out[k][2].append((u or 0)*1000)
        info[k]=(d['formula'],d['name'],d['author'],d['year'])
    if kind=='l':
        for d in datasets('Boiling temperature at pressure P, K',1,'Liquid'):
            k=(d['key'],d['doi'],(d['method'] or '').split(':')[0]+'_Tb','l')
            for dd,v,u in d['pts']:
                kp=key(dd,'Pressure, kPa')
                if kp and dd[kp]>0: out[k][0].append(v); out[k][1].append(dd[kp]*1000); out[k][2].append(0)
            info[k]=(d['formula'],d['name'],d['author'],d['year'])
    return {k:(np.array(v[0]),np.array(v[1]),np.array(v[2]))+info[k] for k,v in out.items() if v[0]}
def Tc_guess(T,p,dH):
    """normal boiling from the fit, Tc=1.5*Tb"""
    iT=1/np.mean(1/T); lp=np.mean(np.log(p)); 
    Tb=1/(1/iT-(np.log(101325)-lp)*R/dH) if dH>0 else iT*1.5
    if not 200<Tb<1200: Tb=min(max(Tb,1.2*iT),900) if Tb>0 else 900
    return 1.5*Tb,Tb
def dZ(T,p,Tc,Tb,M,rho=1000.):
    # Pitzer-Curl/Tsonopoulos B with omega from Tb/Tc (0.4 typical), Pc from Lee-Kesler-like: Pc ~ 101325*exp(..)
    th=Tb/Tc; w=0.4; Pc=101325*10**(7/3*(1+w)*(1/th-1)); Tr=T/Tc
    f0=0.1445-0.33/Tr-0.1385/Tr**2-0.0121/Tr**3-0.000607/Tr**8; f1=0.0637+0.331/Tr**2-0.423/Tr**3-0.008/Tr**8
    B=R*Tc/Pc*(f0+w*f1); Vl=M/1000./rho
    return p*(B-Vl)/(R*T)   # negative
def fitH(T,p,dCp,M,formula,pmax=60e3,minspan=12,n=4):
    m=(p<pmax)&(p>0)&np.isfinite(T)
    T,p=T[m],p[m]
    if len(T)<n or np.ptp(T)<minspan: return None
    Tm=1/np.mean(1/T)
    y=np.log(p)-dCp/R*(Tm/T-1+np.log(T/Tm))   # ln p = a - H/R(1/T-1/Tm) + dCp/R (Tm/T -1 + ln T/Tm)
    X=np.c_[np.ones(len(T)),-(1/T-1/Tm)/R]
    w=np.ones(len(T))
    for i in range(8):
        c=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]; r=y-X@c; s=max(mad(r),1e-4); w=np.sqrt(1/np.maximum(1,np.abs(r)/(2*s)))
    s=max(mad(r),np.std(r)*0.7); cov=np.linalg.inv((X*w[:,None]).T@(X*w[:,None]))*s*s
    Hz=c[1]; Tc,Tb=Tc_guess(T,p,Hz); pm=np.exp(np.mean(np.log(p)))
    dz=np.mean([dZ(t,q,Tc,Tb,M) for t,q in zip(T,p)])
    dz=max(dz,-0.12)
    return dict(H=Hz*(1+dz),eH=np.hypot(np.sqrt(cov[1,1]),0.3*abs(dz)*Hz),Tm=Tm,lnp=c[0],elnp=np.sqrt(cov[0,0]),rms=s,n=len(T),span=np.ptp(T),dz=dz,Tmin=T.min(),Tmax=T.max(),pm=pm)
def all_fits():
    out=[]
    for kind in 'ls':
        for (k,doi,meth,ph),(T,p,u,f,name,auth,yr) in curves(kind).items():
            M=mass(f)
            if not np.isfinite(M): continue
            cpl,src=cp298(k,f,'l')
            if kind=='l': dCp=-(10.58+0.26*cpl)
            else:
                cs,src=cp298(k,f,'s'); dCp=-(0.75+0.15*cs)
            r=fitH(T,p,dCp,M,f)
            if r is None: continue
            r.update(kind=kind,key=k,doi=doi,meth=meth,phase=ph,formula=f,name=name,auth=auth,year=yr,dCp=dCp,cpsrc=src,M=M,upT=np.median(u/p) if np.any(u) else np.nan)
            out.append(r)
    pickle.dump(out,open('data/vp_fits.pkl','wb'))
    print('fits',len(out),collections.Counter(r['kind'] for r in out),'compounds l',len({r['key'] for r in out if r['kind']=='l'}),'s',len({r['key'] for r in out if r['kind']=='s'}))
    print('cp reg',cp_reg('l'),cp_reg('s'))
if __name__=='__main__': all_fits()
