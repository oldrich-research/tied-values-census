"""R1: 1/K_T from rho(p) isotherms against sound speed + calorimetric cp (pure liquids, 0.1 MPa)."""
from lib import *
from scipy.optimize import least_squares
import warnings; warnings.filterwarnings('ignore')
U=collections.defaultdict(lambda: collections.defaultdict(list)); CPd=collections.defaultdict(lambda: collections.defaultdict(list)); RH=collections.defaultdict(lambda: collections.defaultdict(list)); METH=collections.defaultdict(set)
low=lambda p: p is None or 20<=p<=600
for r in recs("ncomp=1 and prop='Speed of sound, m/s' and phase in ('Liquid','Metastable liquid')"):
    for d in table(r):
        if d['T'] and low(d['p']) and 100<d['y']<6000: U[r.keys[0]][r.doi].append((d['T'],d['y'],(d['u'] or .01*d['y'])/2)); METH[('u',r.keys[0],r.doi)].add(r.method)
for r in recs("ncomp=1 and prop in ('Molar heat capacity at constant pressure, J/K/mol','Molar heat capacity at saturation pressure, J/K/mol','Specific heat capacity at constant pressure, J/K/kg') and phase in ('Liquid','Metastable liquid')"):
    M=molmass(CMP[r.keys[0]][1])
    if not M: continue
    f=1 if 'mol' in r.prop else M/1000
    for d in table(r):
        if d['T'] and low(d['p']): CPd[r.keys[0]][r.doi].append((d['T'],d['y']*f,(d['u'] or .04*d['y'])/2*f)); METH[('cp',r.keys[0],r.doi)].add(r.method)
for r in recs("ncomp=1 and prop in ('Mass density, kg/m3','Specific volume, m3/kg','Molar volume, m3/mol','Amount density, mol/m3') and phase in ('Liquid','Metastable liquid','Fluid (supercritical or subcritical phases)')"):
    M=molmass(CMP[r.keys[0]][1])
    if not M: continue
    for d in table(r):
        y=d['y']
        if r.prop.startswith('Spec'): y=1/y
        elif r.prop.startswith('Molar vol'): y=M/1000/y
        elif r.prop.startswith('Amount'): y=y*M/1000
        if d['T'] and 400<y<4000: RH[r.keys[0]][r.doi].append((d['T'],d['p'] if d['p'] is not None else 101.,y,(d['u'] or .002*y)/2)); METH[('rho',r.keys[0],r.doi)].add(r.method)
def interp(pts,T0,win=12,deg=None):
    a=np.array(sorted(pts)); 
    m=np.abs(a[:,0]-T0)<=60; a=a[m]
    if len(a)==0 or a[:,0].min()>T0+2.0 or a[:,0].max()<T0-2.0: return None
    if len(set(a[:,0]))<2:
        return (float(np.median(a[:,1])),float(np.median(a[:,2]))) if abs(a[0,0]-T0)<0.6 else None
    dg=2 if len(set(a[:,0]))>=5 else 1
    c=np.polyfit(a[:,0]-T0,a[:,1],dg); return float(c[-1]),float(np.median(a[:,2]))
def alpha(pts,T0):
    a=np.array([(T,r) for T,p,r,u in pts if p<=600]); 
    if len(a)<3: return None
    a=a[np.abs(a[:,0]-T0)<=60]
    if len(a)<3 or len(set(a[:,0]))<3 or np.ptp(a[:,0])<9 or a[:,0].min()>T0+2 or a[:,0].max()<T0-2: return None
    dg=2 if (len(set(a[:,0]))>=6 and np.ptp(a[:,0])>=35) else 1
    c=np.polyfit(a[:,0]-T0,np.log(a[:,1]),dg)
    if np.std(np.log(a[:,1])-np.polyval(c,a[:,0]-T0))>2e-3: return None
    return float(np.exp(c[-1])),float(-c[-2])
def tait(pts):
    a=np.array([(T,p/1000.,r,u) for T,p,r,u in pts if p<=1.01e5 and 240<=T<=430])
    if len(a)<8: return None
    keep=[]
    for T in sorted(set(np.round(a[:,0],0))):
        m=np.abs(a[:,0]-T)<=0.75; q=a[m]
        if len(set(np.round(q[:,1],2)))>=4 and q[:,1].min()<=2.0 and q[:,1].max()>=9.5: keep.append(q)
    if not keep: return None
    a=np.unique(np.vstack(keep),axis=0); nT=len(keep); T0=a[:,0].mean(); sc=max(np.ptp(a[:,0])/2,10)
    t=(a[:,0]-T0)/sc; p=a[:,1]; r=a[:,2]; span=p.max()
    dr=min(2,nT-1); dB=min(2,nT-1) if nT>=2 else 0
    def model(th,C,tt,pp):
        r0=np.polyval(th[:dr+1],tt); B=np.exp(np.polyval(th[dr+1:dr+2+dB],tt)); return np.log(r0)-np.log(1-C*np.log((B+pp)/(B+0.1)))
    def fit(C):
        x0=np.r_[np.zeros(dr),np.median(r),np.zeros(dB),np.log(120.)]
        if C is None:
            f=least_squares(lambda th: (model(th[:-1],np.exp(th[-1]),t,p)-np.log(r))*1e4,np.r_[x0,np.log(.088)],loss='soft_l1'); return f,np.exp(f.x[-1]),f.x[:-1]
        f=least_squares(lambda th:(model(th,C,t,p)-np.log(r))*1e4,x0,loss='soft_l1'); return f,C,f.x
    free=span>=35
    f,C,th=fit(None if free else .088)
    if free:
        try: cv=np.linalg.inv(f.jac.T@f.jac)*(2*f.cost/max(len(a)-len(f.x),1)); bad=not np.isfinite(cv[-1,-1]) or np.sqrt(abs(cv[-1,-1]))>.12
        except Exception: bad=True
        if bad or not .05<C<.16: f,C,th=fit(.088); free=False
    rms=float(np.sqrt(np.mean((model(th,C,t,p)-np.log(r))**2)))
    if rms>3e-3: return None
    Tmin,Tmax=a[:,0].min(),a[:,0].max()
    def kap(th,C,T):
        tt=(T-T0)/sc; B=np.exp(np.polyval(th[dr+1:dr+2+dB],tt)); return C/(B+0.1)
    extra=[fit(.082),fit(.094)] if not free else []
    try: cov=np.linalg.inv(f.jac.T@f.jac)*(2*f.cost/max(len(a)-len(f.x),1))
    except Exception: return None
    def k(T):
        k0=kap(th,C,T); g=[]
        for i in range(len(f.x)):
            h=max(np.sqrt(abs(cov[i,i]))*.1,1e-9); x=f.x.copy(); x[i]+=h
            g.append(((kap(x[:-1],np.exp(x[-1]),T) if free else kap(x,C,T))-k0)/h)
        g=np.array(g); s=float(np.sqrt(max(g@cov@g,0)))
        if extra: s=np.hypot(s,abs(kap(extra[0][2],extra[0][1],T)-kap(extra[1][2],extra[1][1],T))/2)
        return k0,s
    return k,Tmin,Tmax,rms,span,C,nT
def run(U,CPd,RH,name,verbose=True):
    rows=[];dsr=[];tr=[]
    for k in sorted(set(U)&set(CPd)&set(RH)):
        M=molmass(CMP[k][1]); 
        if not M: continue
        TA={d:tait(v) for d,v in RH[k].items()}; TA={d:v for d,v in TA.items() if v}
        if not TA: continue
        def at(T0):
            us={d:interp(v,T0) for d,v in U[k].items()}; us={d:v for d,v in us.items() if v}
            cs={d:interp(v,T0) for d,v in CPd[k].items()}; cs={d:v for d,v in cs.items() if v}
            al={d:alpha(v,T0) for d,v in RH[k].items()}; al={d:v for d,v in al.items() if v and -1e-4<v[1]<3e-3}
            ks={d:v[0](T0) for d,v in TA.items() if v[1]-3<=T0<=v[2]+3}; ks={d:v for d,v in ks.items() if v[1]<.15*v[0]}
            if not(us and cs and al and ks): return None
            med=lambda x: float(np.median(x)); 
            def se(vals,own): 
                vals=np.array(vals); own=np.median(own); return np.hypot(own/ (len(vals)**.5), (np.ptp(vals)/2/len(vals)**.5 if len(vals)>1 else 0))
            u=med([v[0] for v in us.values()]); su=se([v[0] for v in us.values()],[v[1] for v in us.values()])
            cp=med([v[0] for v in cs.values()]); sc=se([v[0] for v in cs.values()],[v[1] for v in cs.values()])
            r0=med([v[0] for v in al.values()]); a0=med([v[1] for v in al.values()]); sa=se([v[1] for v in al.values()],[.015*a0])
            kt=med([v[0] for v in ks.values()]); sk=se([v[0] for v in ks.values()],[max(v[1],.004*v[0]) for v in ks.values()])
            kS=1/(r0*u*u)*1e12; term=T0*a0*a0*M/1000/(r0*cp)*1e12; kt*=1e6; sk*=1e6
            return dict(T=T0,u=u,su=su,cp=cp,scp=sc,rho=r0,al=a0,sal=sa,kt=kt,sk=sk,kS=kS,term=term,ka=kS+term,us=us,cs=cs,al_=al,ks=ks,r=term/(kS+term),d=np.log(kt/(kS+term)),
                s=np.sqrt((sk/kt)**2+(2*su/u*kS/(kS+term))**2+((2*sa/a0)**2+(sc/cp)**2)*(term/(kS+term))**2))
        best=None
        for T0 in [298.15]+[298.15+s*j for j in range(1,60,1) for s in (1,-1)]:
            best=at(T0)
            if best: break
        if not best: continue
        b=best
        shared=set(b['us'])&set(b['ks'])
        rows.append([k,CMP[k][0],half(k),'IL' if is_ionic(k) else ('HB' if hbond(k) else 'other'),M,b['T'],b['kt'],b['sk'],b['ka'],b['kS'],b['term'],b['u'],b['su'],b['cp'],b['scp'],b['rho'],b['al'],b['d'],b['s'],len(b['us']),len(b['cs']),len(b['ks']),len(shared),';'.join(b['us']),';'.join(b['cs']),';'.join(b['ks'])])
        for T0 in range(260,421,10):
            x=at(float(T0)+.0)
            if x: tr.append([k,CMP[k][0],T0,x['kt'],x['ka'],x['d'],x['s'],x['r']])
        for d,v in b['us'].items(): dsr.append([k,CMP[k][0],'u',d,'/'.join(METH[('u',k,d)]),b['T'],v[0],v[1],np.sqrt(1e12/(b['rho']*(b['kt']-b['term']))) if b['kt']>b['term'] else None])
        for d,v in b['cs'].items(): dsr.append([k,CMP[k][0],'cp',d,'/'.join(METH[('cp',k,d)]),b['T'],v[0],v[1],b['term']*b['cp']/(b['kt']-b['kS']) if b['kt']>b['kS'] else None])
        for d,v in b['ks'].items(): dsr.append([k,CMP[k][0],'kT',d,'/'.join(METH[('rho',k,d)]),b['T'],v[0]*1e6,v[1]*1e6,b['ka']])
    cols='key name half class M T kT_direct s_kT kT_acoustic kS term u s_u cp s_cp rho alpha d s n_u n_cp n_kT shared_doi doi_u doi_cp doi_kT'.split()
    tsv(name+'.tsv',cols,rows,'kT,kS,term in 1/TPa, u m/s, cp J/K/mol; d=ln(kT_direct/kT_acoustic)')
    tsv(name+'_datasets.tsv','key name side doi method T value s_stated value_forced'.split(),dsr); tsv(name+'_T.tsv','key name T kT_direct kT_acoustic d s term_share'.split(),tr)
    return rows
if __name__=='__main__':
    rows=run(U,CPd,RH,'R1_acoustic')
    d=np.array([r[17] for r in rows]); s=np.array([r[18] for r in rows]); S,f=summary(d,s,'R1 all')
    for c in ('IL','HB','other'):
        m=[r[3]==c for r in rows]; summary(d[m],s[m],'  '+c)
    for r,x in sorted(zip(rows,f),key=lambda z:-abs(z[0][17]))[:45]: print(('F ' if x else '  ')+f"{r[1][:45]:45s} {r[3]:5s} T={r[5]:.1f} kT={r[6]:.1f} ka={r[8]:.1f} kS={r[9]:.1f} u={r[11]:.1f} cp={r[13]:.1f} d={r[17]:+.3f} s={r[18]:.3f} n={r[19]},{r[20]},{r[21]} sh={r[22]}")
