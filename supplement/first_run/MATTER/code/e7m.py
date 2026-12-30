"""E7 on binary mixtures (new objects): pressure slope of cp against density surface."""
import sys; sys.path.insert(0,'code')
from lib import *
from e789 import molefrac
AU=pickle.load(open('data/authors.pkl','rb'))
def load(prop):
    g=collections.defaultdict(list); info={}
    for d in datasets(prop,2,'Liquid'):
        ks=d['key'].split('+'); f=d['formula'].split('+')
        if len(ks)!=2 or ks[0]==ks[1]: continue
        Ms=[mass(q) for q in f]
        q=(d['key'],d['doi'])
        for dd,v,u in d['pts']:
            x=molefrac(dd,ks,Ms); kt=key(dd,'Temperature, K'); pk=key(dd,'Pressure, kPa')
            if x is None or not kt or not pk: continue
            g[q].append((x,dd[kt],dd[pk],v))
        info[q]=(d['name'],d['author'],Ms,d['method'])
    return {k:np.array(v,float) for k,v in g.items() if len(v)>10 and np.ptp(np.array(v)[:,2])>8000},info
C,ic=load('Molar heat capacity at constant pressure, J/K/mol'); D,idn=load('Mass density, kg/m3')
rows=[]
for q,A in C.items():
    nm,auth,Ms,meth=ic[q]
    for qd,B in D.items():
        if qd[0]!=q[0]: continue
        x,T,p,r=B.T; ok=r>200; x,T,p,r=x[ok],T[ok],p[ok],r[ok]
        if len(set(np.round(T)))<4: continue
        M=(x*Ms[0]+(1-x)*Ms[1])/1000; y=np.log(M/r); t=(T-T.mean())/50; P=p/1e5; z=2*x-1
        cols=[];ex=[]
        for i in range(4):
            for j in range(3 if len(set(np.round(T)))<6 else 4):
                for k in range(4):
                    if i+j+k<=5 and not(j==3 and k>1): cols.append(z**i*t**j*P**k); ex.append((i,j,k))
        X=np.stack(cols,1)
        if len(y)<2*X.shape[1]: continue
        w=np.ones(len(y))
        for it in range(4):
            c=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]; res=y-X@c; s=mad(res)+1e-6; w=np.sqrt(1/np.maximum(1,abs(res)/(2*s)))
        for x0 in sorted(set(np.round(A[:,0],3))):
            for T0 in sorted(set(np.round(A[:,1],0))):
                m=(abs(A[:,0]-x0)<0.002)&(abs(A[:,1]-T0)<0.7)
                if m.sum()<3 or np.ptp(A[m,2])<8000 or not T.min()-1<=T0<=T.max()+1 or not x.min()-0.05<=x0<=x.max()+0.05 or x0<0.02 or x0>0.98: continue
                sl=np.polyfit(A[m,2]/1e5,A[m,3],1); cp=A[m,3].mean(); e=np.std(A[m,3]-np.polyval(sl,A[m,2]/1e5))/np.std(A[m,2]/1e5)/np.sqrt(m.sum())
                tt=(T0-T.mean())/50; z0=2*x0-1; P0=A[m,2].mean()/1e5
                g0=g1=g2=gp=0
                for cc,(i,j,k) in zip(c,ex):
                    b=cc*z0**i; g0+=b*tt**j*P0**k; g1+=(b*j*tt**(j-1)*P0**k/50 if j else 0); g2+=(b*j*(j-1)*tt**(j-2)*P0**k/2500 if j>1 else 0); gp+=(b*tt**j*k*P0**(k-1) if k else 0)
                V=np.exp(g0); forced=-T0*V*(g2+g1**2)*1e8/cp
                rows.append(dict(key=q[0],name=nm,auth=auth,lab=(AU[q[1]][0] or ['?'])[-1],doi=q[1],meth=meth,x=x0,T=T0,slope=sl[0]/cp,e=e/cp,forced=forced,kT=-gp,doi_r=qd[1],lab_r=(AU[qd[1]][0] or ['?'])[-1],rms=s))
pickle.dump(rows,open('data/e7m_rows.pkl','wb'))
by=collections.defaultdict(list)
for r in rows: by[(r['name'],r['doi'],r['doi_r'])].append(r)
for k,v in sorted(by.items(),key=lambda z:z[1][0]['lab']): 
    d=[r['slope']-r['forced'] for r in v]; print('%-44s %-14s %-18s %s rho %-14s n%3d excess %+.3f mad %.3f kT %.3f ratio %+.2f rms %.1e'%(k[0][:44],v[0]['auth'][:14],v[0]['lab'][:18],k[1],v[0]['lab_r'][:14],len(v),np.median(d),mad(d),np.median([r['kT'] for r in v]),-np.median([(r['slope']-r['forced'])/r['kT'] for r in v]),v[0]['rms']),v[0]['meth'][:18])
print('systems',len({r['key'] for r in rows}),'cp(p) mixture sets',len(C))
