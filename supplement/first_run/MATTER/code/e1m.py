"""E1m: static against acoustic compressibility in binary liquid mixtures (new objects)."""
import sys; sys.path.insert(0,'code')
from lib import *
from e1 import tait_fit,BAD
from e789 import molefrac
import vp
from multiprocessing import Pool
def load(prop):
    g=collections.defaultdict(list); info={}
    for d in datasets(prop,2,'Liquid'):
        ks=d['key'].split('+'); f=d['formula'].split('+')
        if len(ks)!=2 or ks[0]==ks[1]: continue
        Ms=[mass(q) for q in f]
        if not all(np.isfinite(Ms)): continue
        q=(d['key'],d['doi'],(d['method'] or '').split(':')[0])
        for dd,v,u in d['pts']:
            x=molefrac(dd,ks,Ms); kt=key(dd,'Temperature, K'); pk=key(dd,'Pressure, kPa')
            if x is None or not kt: continue
            g[q].append((x,dd[kt],dd[pk] if pk else 101.325,v))
        info[q]=(d['name'],d['author'],Ms,f)
    return {k:np.array(v,float) for k,v in g.items() if v},info
def cpP(k,f,t):
    c=cp_at(k,t,15)
    if c: return c[0],1
    a=atoms(f); c,s,n=vp.cp_reg('l'); return float(np.dot(c,[a[e] for e in vp.A_EL]+[1]))*(1+0.0012*(t-298)),0
def work(a):
    q,A,inf,W=a; out=[]
    k0,k1=q[0].split('+'); nm,auth,Ms,f=inf
    X=np.round(A[:,0],3)
    for x in sorted(set(X)):
        if x<0.02 or x>0.98: continue
        z=abs(A[:,0]-x)<0.0008; B=A[z]
        T,p,r=B[:,1],B[:,2],B[:,3]
        ok=(r>200); T,p,r=T[ok],p[ok],r[ok]
        if len(r)<8 or len(set(np.round(p/1000,1)))<4 or np.ptp(p)<8000 or len(set(np.round(T)))<3: continue
        try: kT,rho0,err,rms,dq,xx=tait_fit(T,p,r)
        except Exception: continue
        if rms>1e-3: continue
        for (qw,w,iw) in W:
            zz=(w[:,2]<700)
            for t in sorted(set(np.round(w[zz,1],1))):
                if not T.min()-1<=t<=T.max()+1: continue
                s=zz&(abs(w[:,1]-t)<0.06); xs,ws=w[s,0],w[s,3]
                if len(xs)<5 or not xs.min()-0.02<=x<=xs.max()+0.02: continue
                n=min(4,len(set(np.round(xs,3)))-2); 
                if n<1: continue
                c=np.polyfit(xs,ws,n); res=np.std(ws-np.polyval(c,xs)); 
                near=np.min(abs(xs-x))
                if near>0.15 or res>4: continue
                ww=np.polyval(c,x); dt=2.
                al=-(np.log(rho0(t+dt))-np.log(rho0(t-dt)))/(2*dt); ro=rho0(t); M=(x*Ms[0]+(1-x)*Ms[1])/1000
                c0,o0=cpP(k0,f[0],t); c1,o1=cpP(k1,f[1],t); cp=x*c0+(1-x)*c1
                ks=1/(ro*ww**2)*1e6; th=t*al**2/(ro*cp/M)*1e6
                out.append(dict(key=q[0],name=nm,x=x,T=t,doi_r=q[1],meth_r=q[2],auth_r=auth,doi_w=qw[1],auth_w=iw[1],delta=np.log(kT(t)/(ks+th)),ekT=err(t)/kT(t),rms=rms,th=th/(ks+th),span=np.ptp(p)/1000,cpm=o0+o1,kT=kT(t),dw=2*res/ww))
    return out
if __name__=='__main__':
    R,ir=load('Mass density, kg/m3'); W,iw=load('Speed of sound, m/s')
    byk=collections.defaultdict(list)
    for q,w in W.items(): byk[q[0]].append((q,w,iw[q]))
    jobs=[(q,A,ir[q],byk[q[0]]) for q,A in R.items() if q[0] in byk and not any(b in q[2] for b in BAD) and np.ptp(A[:,2])>=8000]
    print('jobs',len(jobs)); cp_table()
    with Pool(10) as p: rows=[r for o in p.imap_unordered(work,jobs) for r in o]
    pickle.dump(rows,open('data/e1m_rows.pkl','wb')); print('rows',len(rows),'systems',len({r['key'] for r in rows}))
    AU=pickle.load(open('data/authors.pkl','rb'))
    by=collections.defaultdict(list)
    for r in rows:
        if r['ekT']<0.05: by[(r['key'],r['doi_r'])].append(r)
    O=[(np.median([x['delta'] for x in v]),v[0]['name'],v[0]['auth_r'],AU.get(k[1],([''],))[0][-1],k[1],len(v),mad([x['delta'] for x in v])) for k,v in by.items()]
    d=np.array([o[0] for o in O]); print('system-papers',len(d),'systems',len({k[0] for k in by}),'median',np.median(d),'mad',mad(d))
    L=collections.defaultdict(list)
    for o in O: L[o[3]].append(o)
    for l,v in sorted(L.items(),key=lambda z:np.median([q[0] for q in z[1]])): print('%-32s n=%2d med %+.4f mad %.4f | %s'%(l,len(v),np.median([q[0] for q in v]),mad([q[0] for q in v]),'; '.join('%s %+.3f'%(q[1][:36],q[0]) for q in v[:4])))
