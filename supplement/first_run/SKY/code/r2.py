"""R2: eclipse clock (photometry) against conjunction of the velocity orbit (RVS). argv: look|sealed|all"""
import csv,sys,hashlib,re,numpy as np
mode=sys.argv[1] if len(sys.argv)>1 else 'look'
f=lambda x: float(x) if x not in('',None) else np.nan
T0=2739.375  # J2017.5 in Gaia photometric time (BJD-2455197.5, TCB)
def ma(nu,e):
    E=2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2),np.sqrt(1+e)*np.cos(nu/2)); return E-e*np.sin(E)
def tconj(P,e,w,T,u): return T+P/(2*np.pi)*ma(u-w,e)
def load():
    out=[]
    for r in csv.DictReader(open('raw/ecl_sb1.csv')):
        if not r['solution_type'].startswith('SB1') : continue
        if mode!='all' and (hashlib.sha256(r['source_id'].encode()).digest()[0]<128)!=(mode=='look'): continue
        P,e,w,T=f(r['period']),f(r['eccentricity']),np.radians(f(r['arg_periastron'])),f(r['t_periastron'])
        s=np.array([f(r['period_error']),f(r['eccentricity_error']),np.radians(f(r['arg_periastron_error'])),f(r['t_periastron_error'])])
        fr=f(r['frequency']); rat=fr*P
        c=[float(x) for x in re.findall(r'-?[\d.]+(?:[eE][-+]?\d+)?',r['correlations'])]
        if len(c)<15 or not np.all(np.isfinite(s)): continue
        n=6; C=np.eye(n); k=0
        for j in range(1,n):
            for i in range(j): C[i,j]=C[j,i]=c[k]; k+=1
        ix=[0,3,4,5]; C=C[np.ix_(ix,ix)]*np.outer(s,s)
        def dphi(q,u): return tconj(q[0],q[1],q[2],q[3],u)/P
        q0=np.array([P,e,w,T]); res=[]
        for u in(np.pi/2,3*np.pi/2):
            g=np.array([(dphi(q0+h,u)-dphi(q0-h,u)) for h in np.diag(np.maximum(s*1e-3,1e-9))])/(2*np.maximum(s*1e-3,1e-9))
            res.append((dphi(q0,u),np.sqrt(max(g@C@g,0))))
        p1,p2=f(r['derived_primary_ecl_phase']),f(r['derived_secondary_ecl_phase'])
        t1=f(r['reference_time'])+p1/fr-T0; t2=f(r['reference_time'])+p2/fr-T0
        ec,es=e*np.cos(w),e*np.sin(w); g=np.array([0,np.cos(w),-e*np.sin(w),0]); eec=np.sqrt(g@C@g)
        out.append(dict(id=r['source_id'],P=P,e=e,ee=s[1],w=w,rat=rat,cs=res[0][0],ecs=res[0][1],ci=res[1][0],eci=res[1][1],t1=t1/P,t2=t2/P,ep1=f(r['derived_primary_ecl_phase_error'])/rat,ep2=f(r['derived_secondary_ecl_phase_error'])/rat,d1=f(r['derived_primary_ecl_depth']),d2=f(r['derived_secondary_ecl_depth']),u1=f(r['derived_primary_ecl_duration']),u2=f(r['derived_secondary_ecl_duration']),ec=ec,eec=eec,es=es,K=f(r['semi_amplitude_primary']),eK=f(r['semi_amplitude_primary_error']),n=f(r['rv_n_good_obs_primary']),model=r['model_type'],conf=f(r['conf_spectro_period']),flags=r['flags'],typ=r['solution_type'],sig=f(r['significance']),gof=f(r['gof'])))
    return out
wrap=lambda x: (x+.5)%1-.5
def rs(x): x=np.asarray(x); x=x[np.isfinite(x)]; return 1.4826*np.median(abs(x-np.median(x)))
if __name__=='__main__':
    D=load(); A={k:np.array([d[k] for d in D]) for k in D[0]}
    print(mode,'rows',len(D)); m=abs(A['rat']-1)<.02
    print('same period',m.sum(),'half',np.sum(abs(A['rat']-.5)<.01),'double',np.sum(abs(A['rat']-2)<.04))
    d1=wrap(A['t1']-A['cs']); d1i=wrap(A['t1']-A['ci'])   # primary eclipse at superior conj of the visible star, or at inferior
    m&=np.isfinite(d1)&(A['ecs']<.03)&(A['ep1']<.02)
    sup=abs(d1)<abs(d1i)
    print('usable',m.sum(),'primary eclipse nearest to superior conjunction of the visible star',np.mean(sup[m]).round(3))
    d=np.where(sup,d1,d1i); e_=np.hypot(np.where(sup,A['ecs'],A['eci']),A['ep1'])
    print('d phase: median',np.median(d[m]),'rsd',rs(d[m]),'median err',np.median(e_[m]),'hist |d|',np.histogram(abs(d[m]),[0,.005,.01,.02,.05,.1,.2,.26])[0])
    p=d/e_
    print('pull median',np.median(p[m]).round(3),'f',rs(p[m]).round(2),'>2,3,5',[np.mean(abs(p[m])>k).round(3) for k in(2,3,5)])
    ell=np.array(['ELLIPSOIDAL' in x for x in A['model']]); narrow=(A['u1']<.15)
    def rep(k,l):
        k=k&m
        if k.sum()>15: print(f"  {l:32s} N {k.sum():5d} med d {np.median(d[k]):8.5f}±{1.25*rs(d[k])/np.sqrt(k.sum()):.5f} P, in time {np.median(d[k]*A['P'][k])*24:7.3f} h rsd {rs(d[k]):.4f} f {rs(p[k]):.2f} >5s {np.mean(abs(p[k])>5):.3f} sup {np.mean(sup[k]):.2f}")
    rep(m,'all'); rep(narrow,'narrow eclipse'); rep(~narrow,'wide'); rep(sup,'superior'); rep(~sup,'inferior')
    for lo,hi in((0,1),(1,2),(2,3),(3,5),(5,10),(10,20),(20,50),(50,2000)): rep((A['P']>=lo)&(A['P']<hi),f'P {lo}-{hi} d'); rep(sup&(A['P']>=lo)&(A['P']<hi)&narrow,f'   sup narrow P {lo}-{hi} d')
    # spacing: e cos w
    t=wrap(A['t2']-A['t1']-.5)      # phase excess of secondary over primary + 1/2
    # exact for i=90: spacing (T_inf - T_sup)/P -1/2 from e,w ; small e: 2/pi e cos w
    X=wrap(A['ci']-A['cs']-.5); obs=np.where(sup,t,-t)
    eX=2/np.pi*A['eec']; eo=np.hypot(A['ep1'],A['ep2'])
    k=m&np.isfinite(obs)&(eX<.03)&(eo<.01)&(A['u1']<.2)&(A['u2']<.2)&(A['d2']>.01)
    dd=obs-X; pp=dd/np.hypot(eX,eo)
    print('SPACING N',k.sum(),'med d',np.median(dd[k]),'rsd',rs(dd[k]),'f',rs(pp[k]),'>2,3,5',[np.mean(abs(pp[k])>q).round(3) for q in(2,3,5)])
    fake=k&(A['e']/A['ee']>4)&(abs(obs)<.004)
    print('orbits with e>4 sigma',np.sum(k&(A['e']/A['ee']>4)),'of which eclipses say |e cos w|<0.006:',fake.sum())
    np.savez('/tmp/r2.npz',**{q:A[q] for q in A},d=d,err=e_,m=m,sup=sup,k=k,obs=obs,X=X,eX=eX,eo=eo)
