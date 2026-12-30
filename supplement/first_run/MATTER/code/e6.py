"""E6: freezing point depression limit against calorimetric heat of fusion."""
import sys; sys.path.insert(0,'code')
from lib import *
import e45
F=e45.fus(); TM=e45.tms(); wb=pickle.load(open('data/wb.pkl','rb'))
def bestTm(k):
    t=[x[0] for x in TM.get(k,[])]
    if not t and k in wb: t=[x[0] for x in wb[k]['pt'].get('Tfus',[]) if x[0]]
    return t
def curvesets():
    out=collections.defaultdict(list); info={}
    for d in datasets('Solid-liquid equilibrium temperature, K',2):
        ph=json.loads(d['phases'])
        if any('intercomp' in (x or '') or 'solid sol' in (x or '').lower() for x in ph) or not any('rystal' in (x or '') for x in ph): continue
        ks=d['key'].split('+')
        for dd,v,u in d['pts']:
            kx=key(dd,'Mole fraction|')
            if not kx: continue
            c=kx.split('|')[1]; x=dd[kx]
            pk=key(dd,'Pressure, kPa'); 
            if pk and dd[pk]>2000: continue
            if c not in ks: continue
            o=[q for q in ks if q!=c][0] if len(set(ks))==2 else None
            if o is None: continue
            out[(d['key'],d['doi'],(d['method'] or '').split(':')[0],'T')].append((c,o,x,v,(u or 1.)/2))
        info[(d['key'],d['doi'],(d['method'] or '').split(':')[0],'T')]=d
    for d in datasets('Mole fraction',2,'Liquid'):
        ph=json.loads(d['phases'])
        if not any('rystal' in (x or '') for x in ph) or any('intercomp' in (x or '') for x in ph): continue
        ks=d['key'].split('+'); c=d['pcomp']
        if c not in ks or len(set(ks))<2: continue
        o=[q for q in ks if q!=c][0]
        for dd,v,u in d['pts']:
            kt=key(dd,'Temperature, K'); pk=key(dd,'Pressure, kPa')
            if not kt or (pk and dd[pk]>2000): continue
            out[(d['key'],d['doi'],(d['method'] or '').split(':')[0],'x')].append((c,o,v,dd[kt],0.5))
        info[(d['key'],d['doi'],(d['method'] or '').split(':')[0],'x')]=d
    return out,info
def main(v2=False):
    rows=[]; out,info=curvesets()
    for q,pts in out.items():
        d=info[q]
        for c in q[0].split('+'):
            P=[(x if a==c else 1-x,T,u) for a,o,x,T,u in pts]
            x=np.array([p[0] for p in P]); T=np.array([p[1] for p in P]); u=np.array([p[2] for p in P])
            hf=[z for z in F.get(c,[]) ]
            if c in wb and not hf: hf=[dict(H=z['H']*1e3,u=500.,T=z['T'],doi='WB:'+z['ref'],meth='WB') for z in wb[c]['fus'] if z['H'] and z['T']]
            if not hf: continue
            tpure=T[x>0.9995]; own=len(tpure)>0
            tm=bestTm(c)
            if own: Tm=np.median(tpure); eT=0.15
            elif tm: Tm=np.median(tm); eT=0.7
            else: continue
            if tm and abs(Tm-np.median(tm))>6: continue
            m=(x>0.6)&(x<0.985)&(T<Tm-0.3)&(T>Tm*0.7)
            if m.sum()<4: continue
            X=1-x[m]; Y=-R*np.log(x[m])/(1/T[m]-1/Tm)
            # monotone liquidus of c only (stop at eutectic): keep points where T decreases with X
            o=np.argsort(X); X,Y,t,uu=X[o],Y[o],T[m][o],u[m][o]
            keep=[0]
            for i in range(1,len(X)):
                if t[i]<=t[keep[-1]]+0.3: keep.append(i)
                else: break
            X,Y,t=X[keep],Y[keep],t[keep]
            if len(X)<4 or X.min()>0.2 or np.ptp(X)<0.06: continue
            if v2:
                # regular-solution form (exact limit, curvature A,B free): 1/T-1/Tm = (R/H)(-ln x - A X^2 - B X^3)
                Z=1/t-1/Tm; sT=np.hypot(0.25,np.median(uu)/2 if np.median(uu)<1.5 else 0.5); w=t*t/sT
                nb=3 if len(X)>=7 and np.ptp(X)>0.2 else 2
                A=np.stack([-np.log(1-X)*R,-X**2*R,-X**3*R][:nb]+[np.ones_like(X)],1)
                # last column: shift of 1/Tm, prior sigma eT
                Ap=np.vstack([A*w[:,None],np.r_[np.zeros(nb),1.]*Tm*Tm/eT]); yp=np.r_[Z*w,0.]
                c3=np.linalg.lstsq(Ap,yp,rcond=None)[0]; r=yp-Ap@c3; s=max(1.,np.sqrt(np.sum(r**2)/max(1,len(X)-nb)))
                cv=np.linalg.inv(Ap.T@Ap)*s*s
                cf=[1/c3[0],c3[1]/c3[0]]; cov=np.array([[cv[0,0]/c3[0]**4]])
            else:
                w=(Tm-t)/(np.hypot(eT,0.2)*Y)  # rel err ~ eT/(Tm-t)
                A=np.c_[np.ones(len(X)),X]
                cf=np.linalg.lstsq(A*w[:,None],Y*w,rcond=None)[0]; r=(Y-A@cf)*w; s=max(1.,np.sqrt(np.sum(r**2)/max(1,len(X)-2)))
                cov=np.linalg.inv((A*w[:,None]).T@(A*w[:,None]))*s*s
            H=np.median([z['H'] for z in hf]); uH=np.median([z['u'] for z in hf])
            if H<=0 or cf[0]<=0: d1=np.nan
            else: d1=np.log(H/cf[0])
            rows.append(dict(key=c,partner=[z for z in q[0].split('+') if z!=c][0],sys=d['name'],doi=q[1],meth=q[2],kind=q[3],auth=d['author'],year=d['year'],Tm=Tm,own=own,H=H,uH=uH,nH=len(hf),Hc=cf[0],eHc=np.sqrt(cov[0,0]),slope=cf[1]*(cf[0] if v2 else 1),n=len(X),xmax=1-X.min(),xmin=1-X.max(),delta=d1,sig=np.hypot(uH/H,np.sqrt(cov[0,0])/max(cf[0],1)),hfs=[(z['H'],z['doi'],z['meth']) for z in hf]))
    pickle.dump(rows,open('data/e6v2_rows.pkl' if v2 else 'data/e6_rows.pkl','wb')); print('curves',len(rows),'objects',len({r['key'] for r in rows}),'A',len({r['key'] for r in rows if half(r['key'])=='A'}))
if __name__=='__main__': main(); main(True)
