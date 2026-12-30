"""R2: calorimetric excess heat capacity against the temperature derivative of the calorimetric excess enthalpy."""
from lib import *
from r5_liquidus import med,frac
def rk(x,y,n):
    w=x*(1-x); A=np.vander(2*x-1,n,increasing=True)*w[:,None]; c,_,_,_=np.linalg.lstsq(A,y,rcond=None); rr=y-A@c
    s2=float(rr@rr)/max(len(x)-n,1); cov=np.linalg.pinv(A.T@A)*s2
    return lambda t:(float(((np.vander([2*t-1],n,increasing=True)*t*(1-t))@c)[0]),float(np.sqrt(((np.vander([2*t-1],n,increasing=True)*t*(1-t))@cov@(np.vander([2*t-1],n,increasing=True)*t*(1-t)).T)[0,0])))
H=collections.defaultdict(list)
for r in recs("ncomp=2 and prop like 'Excess molar enthalpy%'"):
    M=[molmass(CMP[k][1]) for k in r.keys]; o=0 if r.keys[0]<r.keys[1] else 1; key=tuple(sorted(r.keys))
    for d in table(r):
        x=frac(d['comp'],o,M)
        if x is None or not d['T'] or (d['p'] is not None and d['p']>2100): continue
        H[(key,r.doi,round(d['T'],1))].append((x,d['y']*1000,r.method))
HI=collections.defaultdict(list)
for (key,doi,T),v in H.items():
    a=np.array([(x,y) for x,y,m in v]); a=a[(a[:,0]>0)&(a[:,0]<1)]
    if len(a)<5 or a[:,0].min()>.35 or a[:,0].max()<.65: continue
    f=rk(a[:,0],a[:,1],min(4,len(a)-2)); HI[key].append((T,doi,f,v[0][2]))
PURE=collections.defaultdict(list)
for r in recs("ncomp=1 and prop in ('Molar heat capacity at constant pressure, J/K/mol','Molar heat capacity at saturation pressure, J/K/mol') and phase in ('Liquid','Metastable liquid')"):
    for d in table(r):
        if d['T'] and (d['p'] is None or d['p']<=600): PURE[r.keys[0]].append((r.doi,d['T'],d['y']))
def pure(k,T,doi):
    by=collections.defaultdict(list)
    for d,t,y in PURE[k]:
        if abs(t-T)<=12: by[d].append((t,y))
    def at(v):
        v=np.array(v)
        if len(set(v[:,0]))>=2 and v[:,0].min()<=T+1 and v[:,0].max()>=T-1: return float(np.polyval(np.polyfit(v[:,0]-T,v[:,1],1),0))
        n=v[np.argmin(np.abs(v[:,0]-T))]; return float(n[1]) if abs(n[0]-T)<1 else None
    if doi in by and at(by[doi]) is not None: return at(by[doi]),True
    w=[at(v) for v in by.values()]; w=[x for x in w if x is not None]
    return (med(w),False) if w else (None,False)
C=collections.defaultdict(list)
for r in recs("ncomp=2 and prop in ('Molar heat capacity at constant pressure, J/K/mol','Specific heat capacity at constant pressure, J/K/kg','Heat capacity at constant pressure per volume, J/K/m3','Excess molar heat capacity, J/K/mol') and phase='Liquid'"):
    M=[molmass(CMP[k][1]) for k in r.keys]; o=0 if r.keys[0]<r.keys[1] else 1; key=tuple(sorted(r.keys))
    if 'per volume' in r.prop: continue
    for d in table(r):
        x=frac(d['comp'],o,M)
        if x is None or not d['T'] or (d['p'] is not None and d['p']>2100): continue
        y=d['y']; 
        if r.prop.startswith('Spec'): y*= (x*M[o]+(1-x)*M[1-o])/1000
        C[(key,r.doi,round(d['T'],1),r.prop.startswith('Excess'))].append((x,y,r.method,(d['u'] or 0)/2))
CI=collections.defaultdict(list)
for (key,doi,T,ex),v in C.items():
    a=np.array([(x,y,u) for x,y,m,u in v]); 
    if not ex:
        e=[]; same=[]
        for side,k in ((1,key[0]),(0,key[1])):
            q=a[np.abs(a[:,0]-side)<1e-6]
            if len(q): e.append(float(np.median(q[:,1]))); same.append(True)
            else: p,sm=pure(k,T,doi); e.append(p); same.append(sm)
        if None in e: continue
        a=a.copy(); a[:,1]-= a[:,0]*e[0]+(1-a[:,0])*e[1]; sm=all(same); base=(e[0]+e[1])/2
    else: sm=True; base=200.
    a=a[(a[:,0]>1e-6)&(a[:,0]<1-1e-6)]
    if len(a)<4 or a[:,0].min()>.35 or a[:,0].max()<.65: continue
    CI[key].append((T,doi,rk(a[:,0],a[:,1],min(3,len(a)-1)),v[0][2],sm,ex,base))
rows=[]
for key in sorted(set(HI)&set(CI)):
    hs=sorted(HI[key],key=lambda z:(z[0],z[1])); Ts=sorted({h[0] for h in hs}); best=None
    if Ts[-1]-Ts[0]<4.9: continue
    for T,doi,f,m,sm,ex,base in CI[key]:
        for x0 in (.3,.5,.7):
            # line through all HE isotherms within 25 K around T
            pts=[(h[0],*h[2](x0),h[1]) for h in hs if abs(h[0]-T)<=26]
            if len({p[0] for p in pts})<2 or max(p[0] for p in pts)-min(p[0] for p in pts)<4.9: continue
            a=np.array([(p[0],p[1],np.hypot(p[2],.01*abs(p[1])+2)) for p in pts]); w=1/a[:,2]
            deg=2 if len(set(a[:,0]))>=4 else 1
            A=np.vander(a[:,0]-T,deg+1)*w[:,None]; c,_,_,_=np.linalg.lstsq(A,a[:,1]*w,rcond=None); rr=a[:,1]*w-A@c; q=max(1.,float(rr@rr)/max(len(a)-deg-1,1)); sl=float(c[-2]); ss=float(np.sqrt(np.linalg.inv(A.T@A)[-2,-2]*q))
            off=min(abs(a[:,0]-T)) if T<a[:,0].min() or T>a[:,0].max() else 0
            y,sy=f(x0); sc=float(np.hypot(sy,(.002 if sm else .006)*base))
            rows.append([key[0]+'|'+key[1],CMP[key[0]][0],CMP[key[1]][0],half('|'.join(key)),T,x0,y,sc,sl,ss,y-sl,float(np.hypot(sc,ss)),float(np.interp(T,a[:,0][np.argsort(a[:,0])],a[:,1][np.argsort(a[:,0])])),len({p[3] for p in pts}),len(a),off,sm,ex,m,doi,';'.join(sorted({p[3] for p in pts})),bool({p[3] for p in pts}&{doi})])
cols='key comp1 comp2 half T x1 CpE_cal s_cal dHE_dT s_slope d s HE n_HEpapers n_iso T_outside pure_same_paper published_CpE method doi_Cp doi_HE same_paper'.split()
tsv('R2_cpe.tsv',cols,rows,'J/K/mol; CpE_cal from calorimetric Cp, dHE_dT from HE isotherms (J/mol) within 26 K')
if __name__=='__main__':
    by=collections.defaultdict(list)
    for r in rows:
        if r[5]==.5: by[r[0]].append(r)
    one=[sorted(v,key=lambda r:r[11])[0] for v in by.values()]
    d=np.array([r[10] for r in one]); s=np.array([r[11] for r in one]); summary(d,s,f'R2 systems (all {len([r for r in rows if r[5]==.5])} isotherms)')
    for r in sorted(one,key=lambda r:-abs(r[10])): print(f"{r[1][:26]:26s}+{r[2][:26]:26s} T={r[4]:.0f} CpE={r[6]:+.2f}({r[7]:.2f}) dHE/dT={r[8]:+.2f}({r[9]:.2f}) d={r[10]:+.2f} s={r[11]:.2f} HE={r[12]:.0f} n={r[13]},{r[14]} pure={r[16]} ex={r[17]} {r[18][:18]} same={r[21]} {len(by[r[0]])}")
