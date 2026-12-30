import sqlite3,json,hashlib,re,numpy as np,collections,pickle,os
R=8.314462618
ROOT='MATTER/'
con=sqlite3.connect('/tmp/tml.db' if os.path.exists('/tmp/tml.db') else ROOT+'data/tml.db')
def half(k): return 'A' if int(hashlib.sha1(k.encode()).hexdigest(),16)%2==0 else 'B'
def key(s,name):
    for k in s:
        if name in k: return k
def datasets(prop,nc=1,phase=None,like=None,extra=''):
    q='select id,doi,year,author,keys,names,formulas,method,pphase,cons,npt,phases,pcomp,refphase from ds where nc=? and prop=?'
    a=[nc,prop]
    if phase: q+=' and pphase=?'; a.append(phase)
    if like: q+=' and pphase like ?'; a.append(like)
    q+=extra
    for r in con.execute(q,a).fetchall():
        d=dict(zip(['id','doi','year','author','key','name','formula','method','pphase','cons','npt','phases','pcomp','refphase'],r))
        cons=json.loads(d['cons']); d['cons']=cons
        pts=[]
        for v,val,u,rep in con.execute('select v,val,u,rep from pt where ds=?',(d['id'],)):
            dd={k:x for k,x in cons}; dd.update(json.loads(v)); pts.append((dd,val,u if u is not None else (rep*2 if rep else None)))
        d['pts']=pts
        yield d
def TP(d):
    """arrays T,p(kPa),val,u"""
    T=[];p=[];v=[];u=[]
    for dd,val,uu in d['pts']:
        kt=key(dd,'Temperature, K'); kp=key(dd,'Pressure, kPa')
        T.append(dd.get(kt,np.nan) if kt else np.nan); p.append(dd.get(kp,101.325) if kp else 101.325); v.append(val); u.append(uu if uu is not None else np.nan)
    return tuple(np.array(x,float) for x in (T,p,v,u))
def atoms(f):
    d=collections.Counter()
    for e,n in re.findall(r'([A-Z][a-z]?)(\d*)',f or ''): d[e]+=int(n) if n else 1
    return d
MASS=dict(H=1.00794,C=12.0107,N=14.0067,O=15.9994,F=18.9984032,S=32.065,Cl=35.453,Br=79.904,I=126.90447,Si=28.0855,P=30.973762,B=10.811,Li=6.941,Na=22.98977,K=39.0983,D=2.0141,Ar=39.948,He=4.0026,Ne=20.18,Kr=83.8,Xe=131.29,Fe=55.845,Sn=118.71,Ge=72.64,Se=78.96,Al=26.9815,Zn=65.38,Cu=63.546,Co=58.933,Ni=58.693,Ti=47.867,Mg=24.305,Ca=40.078,Cs=132.905,Rb=85.468,Ag=107.868,Cd=112.411,Hg=200.59,Pb=207.2,Ga=69.723,In=114.818,Te=127.6,Cr=51.996,Mn=54.938,Sb=121.76,As=74.9216,Bi=208.98,W=183.84,Mo=95.96,Re=186.207,Pt=195.084,Pd=106.42,Zr=91.224,Hf=178.49,V=50.9415,Ba=137.327,Sr=87.62,La=138.905,Ce=140.116,Nd=144.242,U=238.029)
def mass(f):
    a=atoms(f)
    try: return sum(MASS[k]*n for k,n in a.items())
    except KeyError: return np.nan
def mad(x): x=np.asarray(x); return 1.4826*np.median(np.abs(x-np.median(x)))
_cp={}
def cp_table():
    """key-> list of (T,cp,u) measured liquid cp near 0.1 MPa, J/K/mol"""
    global _cp
    if _cp: return _cp
    out=collections.defaultdict(list)
    for prop in ('Molar heat capacity at constant pressure, J/K/mol','Molar heat capacity at saturation pressure, J/K/mol'):
        for ph in ('Liquid','Metastable liquid'):
            for d in datasets(prop,1,ph):
                T,p,v,u=TP(d); m=(p<600)&np.isfinite(T)&(v>5)
                if m.sum(): out[d['key']].append((T[m],v[m],u[m],d))
    _cp=out; return out
def cp_at(key,T0,ext=8):
    """median over papers of local linear interpolation at T0; returns cp,spread,n"""
    vals=[]
    for T,v,u,d in cp_table().get(key,[]):
        if T.min()-ext<=T0<=T.max()+ext:
            o=np.argsort(T); T=T[o]; v=v[o]
            w=np.abs(T-T0)<=max(20,1.01*np.sort(np.abs(T-T0))[min(2,len(T)-1)])
            if w.sum()>=3 and np.ptp(T[w])>3: c=np.polyfit(T[w]-T0,v[w],1)[1]
            else: c=np.interp(T0,T,v)
            vals.append(c)
    if not vals: return None
    return np.median(vals),(mad(vals) if len(vals)>2 else (np.ptp(vals)/1.4 if len(vals)>1 else np.nan)),len(vals)
