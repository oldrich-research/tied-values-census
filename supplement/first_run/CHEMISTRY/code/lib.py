"""Shared readers for the flattened ThermoML archive (sqlite made by 01_flatten_thermoml.py)."""
import sqlite3,json,re,hashlib,os,collections
import numpy as np
RAW=os.environ.get('RAW','CHEMISTRY/raw')
OUT='CHEMISTRY/data'
R=8.314462618
MASS=dict(H=1.008,D=2.014,He=4.0026,Li=6.94,Be=9.0122,B=10.81,C=12.011,N=14.007,O=15.999,F=18.998,Ne=20.18,Na=22.990,Mg=24.305,Al=26.982,Si=28.085,P=30.974,S=32.06,Cl=35.45,Ar=39.948,K=39.098,Ca=40.078,Ti=47.867,V=50.942,Cr=51.996,Mn=54.938,Fe=55.845,Co=58.933,Ni=58.693,Cu=63.546,Zn=65.38,Ga=69.723,Ge=72.630,As=74.922,Se=78.971,Br=79.904,Kr=83.798,Rb=85.468,Sr=87.62,Y=88.906,Zr=91.224,Nb=92.906,Mo=95.95,Ru=101.07,Rh=102.91,Pd=106.42,Ag=107.87,Cd=112.41,In=114.82,Sn=118.71,Sb=121.76,Te=127.60,I=126.90,Xe=131.29,Cs=132.91,Ba=137.33,La=138.91,Ce=140.12,Pr=140.91,Nd=144.24,Sm=150.36,Eu=151.96,Gd=157.25,Tb=158.93,Dy=162.50,Ho=164.93,Er=167.26,Tm=168.93,Yb=173.05,Lu=174.97,Hf=178.49,Ta=180.95,W=183.84,Re=186.21,Os=190.23,Ir=192.22,Pt=195.08,Au=196.97,Hg=200.59,Tl=204.38,Pb=207.2,Bi=208.98,Th=232.04,U=238.03)
def molmass(f):
    if not f: return None
    m=0.0
    for a,b in re.findall(r'([A-Z][a-z]?)(\d*\.?\d*)',f):
        if a not in MASS: return None
        m+=MASS[a]*(float(b) if b else 1.0)
    return m or None
db=sqlite3.connect(f'file:{RAW}/tml.sqlite?mode=ro',uri=True)
CMP={k:(n,f) for k,n,f in db.execute('select key,name,formula from cmp')}
CIT={d:(t,a,j,y) for d,t,a,j,y in db.execute('select doi,title,authors,journal,year from cit')}
Rec=collections.namedtuple('Rec','id doi year ncomp keys names prop method phase phases refphase pres solvent cons vars lev rows')
def recs(where,args=()):
    for r in db.execute("select id,doi,year,ncomp,keys,names,prop,method,phase,phases,refphase,pres,solvent,cons,vars,lev,data from ds where kind='mix' and "+where,args):
        yield Rec(r[0],r[1],r[2],r[3],r[4].split('|'),r[5].split('|'),r[6],r[7] or '',r[8],json.loads(r[9]),r[10],json.loads(r[11]),r[12],json.loads(r[13]),json.loads(r[14]),r[15],json.loads(r[16]))
def table(r):
    """list of dicts: T, p, comp list [(label,compidx,phase,value)], y, u(95% or None)"""
    out=[]
    base=dict(T=None,p=None); cc=[]
    for l,c,ph,v in r.cons:
        if l and l.startswith('Temperature'): base['T']=v
        elif l and l.startswith('Pressure'): base['p']=v
        else: cc.append((l,c,ph,v))
    for v,y,u in r.rows:
        d=dict(base); comp=list(cc)
        for (l,c,ph),x in zip(r.vars,v):
            if x is None: continue
            if l.startswith('Temperature'): d['T']=x
            elif l.startswith('Pressure'): d['p']=x
            else: comp.append((l,c,ph,x))
        d['comp']=comp; d['y']=y; d['u']=u; out.append(d)
    return out
def half(key): return 'A' if int(hashlib.sha256(key.encode()).hexdigest()[0],16)%2==0 else 'B'
def mad(x):
    x=np.asarray(x,float); return 1.4826*np.median(np.abs(x-np.median(x)))
def tsv(name,cols,rows,head=''):
    with open(f'{OUT}/{name}','w',encoding='utf-8') as f:
        for l in head.splitlines(): f.write('# '+l+'\n')
        f.write('\t'.join(cols)+'\n')
        for r in rows: f.write('\t'.join('' if v is None else (f'{v:.6g}' if isinstance(v,(float,np.floating)) else str(v)) for v in r)+'\n')
def summary(d,s,label=''):
    d=np.asarray(d,float); s=np.asarray(s,float); S=mad(d); p=np.abs(d)/s; h=np.abs(d)/np.sqrt(s*s+S*S)
    f=(h>=4)&(np.abs(d)>=3*S)&(np.abs(d-np.median(d))>=3*S)
    print(f'{label}: n={len(d)} median={np.median(d):+.4g} S={S:.4g} >2s {100*np.mean(p>2):.0f}% >3s {100*np.mean(p>3):.0f}% >5s {100*np.mean(p>5):.0f}% failures {f.sum()}')
    return S,f
ION=re.compile(r'ium\b|ide\b.*ium|imidazol.*(ate|ide)|\bsalt|ammonium|phosphonium|pyridinium|sulfonium|hydrochloride|\b(lithium|sodium|potassium|cesium|rubidium|calcium|magnesium|barium|strontium)\b',re.I)
def is_ionic(key): 
    n=CMP.get(key,('',''))[0]; return bool(ION.search(n))
def hbond(key):
    n=CMP.get(key,('',''))[0].lower(); return bool(re.search(r'ol\b|acid|amine\b|water|amide|glycol|phenol|cresol|diol|triol|aniline',n)) and not is_ionic(key)
