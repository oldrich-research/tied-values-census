"""R8 (second pass): shift of the azeotrope with temperature against calorimetry (exact consequence of Gibbs-Helmholtz at the point y=x):
   f = ln[y1 x2/(x1 y2)] = ln(g1/g2)+ln(P1s/P2s) = 0 ->  R T^2 f_x dx_az/dT = dHE/dx1 - (Hv1-Hv2),  Hv_i = R T^2 dlnP_i/dT (apparent, gas imperfection cancels at y=x, P equal).
   left: vapour-liquid compositions only; right: heat of mixing (calorimeter) and slopes of the pure vapour pressures."""
from lib import *
from r5_liquidus import med,frac
# 1. VLE curves -> azeotropes
BT={}
for r in recs("ncomp=2 and prop like 'Boiling temperature%'"):
    for d in table(r):
        o=frac(d['comp'],0,[1,1])
        if o is not None: BT.setdefault((r.doi,tuple(r.keys)),[]).append((o,d['p'],d['y']))
curves=collections.defaultdict(list)
for r in recs("ncomp=2 and prop='Mole fraction' and phase='Gas' and phases like '%Liquid%'"):
    c=r.pres[3]
    if c not in(0,1): continue
    flip=r.keys[0]>r.keys[1]; key=tuple(sorted(r.keys)); bt=BT.get((r.doi,tuple(r.keys)),[])
    for d in table(r):
        x=frac([z for z in d['comp'] if z[2] and 'Liquid' in z[2]],0,[1,1]); 
        if x is None: continue
        y=d['y'] if c==0 else 1-d['y']; T=d['T']; p=d['p']; iso='T' if (T and any(z[0] and z[0].startswith('Temp') for z in r.cons)) else 'p'
        if T is None and bt and p:
            m=[b for b in bt if abs(b[0]-x)<2e-4 and b[1] and abs(b[1]/p-1)<.02]; T=med([b[2] for b in m]) if m else None
        if T is None: continue
        if flip: x,y=1-x,1-y
        if iso=='p': lab=('p',round(p,0) if p and p<200 else (round(p,-1) if p else None))
        else: lab=('T',round(T,0))
        curves[(key,r.doi,lab)].append((x,y,T,p))
AZ=collections.defaultdict(list)
for (key,doi,lab),v in curves.items():
    a=np.array([(x,y,T) for x,y,T,p in v if .02<x<.98 and .005<y<.995]); 
    if len(a)<7: continue
    if lab[0]=='p' and lab[1] is None: continue
    f=np.log(a[:,1]*(1-a[:,0])/(a[:,0]*(1-a[:,1]))); x=a[:,0]; o=np.argsort(x); x,f,T=x[o],f[o],a[o,2]
    # crossing
    c=np.polyfit(x,f,3 if len(x)>=9 else 2); rt=[z.real for z in np.roots(c) if abs(z.imag)<1e-9 and .04<z.real<.96 and x.min()<z.real<x.max()]
    if len(rt)!=1: continue
    x0=rt[0]; w=np.abs(x-x0)<.35
    if w.sum()<5: w=np.abs(x-x0)<.5
    if w.sum()<5: continue
    dg=2; A=np.vander(x[w]-x0,dg+1); cc,_,_,_=np.linalg.lstsq(A,f[w],rcond=None); rr=f[w]-A@cc; s2=max(float(rr@rr)/max(w.sum()-3,1),.01**2); cov=np.linalg.inv(A.T@A)*s2
    fx=cc[-2]; dx=-cc[-1]/fx; s_x=np.sqrt(cov[-1,-1])/abs(fx); 
    if abs(dx)>.15 or s_x>.05 or np.sqrt(s2)>.15: continue
    q=np.polyfit(x[w]-x0,T[w],2); T0=float(np.polyval(q,dx)); AZ[key].append((T0,float(x0+dx),float(np.hypot(s_x,.006)),float(fx+2*cc[0]*dx),float(np.sqrt(cov[-2,-2])),doi,'curve'))
AT={}
for r in recs("ncomp=2 and prop like 'Azeotropic temp%'"):
    for d in table(r): AT.setdefault((r.doi,tuple(r.keys)),[]).append((d['p'],d['y']))
for r in recs("ncomp=2 and prop like 'Azeotropic composition: mole%'"):
    key=tuple(sorted(r.keys)); c=r.pres[3]
    if c not in(0,1): continue
    for d in table(r):
        T=d['T']
        if T is None:
            m=[t for p,t in AT.get((r.doi,tuple(r.keys)),[]) if p and d['p'] and abs(p/d['p']-1)<.01]; T=med(m) if m else None
        if T is None: continue
        x=d['y'] if r.keys[c]==key[0] else 1-d['y']
        if .03<x<.97: AZ[key].append((T,x,max((d['u'] or .02)/2,.006),None,None,r.doi,'listed'))
# 2. heat of mixing
HE=collections.defaultdict(lambda: collections.defaultdict(list))
for r in recs("ncomp=2 and prop like 'Excess molar enthalpy%'"):
    key=tuple(sorted(r.keys)); o=r.keys.index(key[0])
    for d in table(r):
        x=frac(d['comp'],o,[molmass(CMP[k][1]) for k in r.keys])
        if x is not None and d['T'] and (d['p'] is None or d['p']<2100): HE[key][(r.doi,round(d['T'],0))].append((x,d['y']))
def slope_he(key,x0,T):
    out=[]
    for (doi,Th),v in HE.get(key,{}).items():
        a=np.array(sorted(v)); a=a[(a[:,0]>0)&(a[:,0]<1)]
        if len(a)<6 or a[:,0].min()>.3 or a[:,0].max()<.7: continue
        s=[]
        for n in (3,4,5):
            if len(a)<n+2: continue
            z=lambda t:np.vander(2*t-1,n,increasing=True)*(t*(1-t))[:,None]; c,_,_,_=np.linalg.lstsq(z(a[:,0]),a[:,1],rcond=None); h=1e-4; s.append(float(((z(np.array([x0+h]))-z(np.array([x0-h])))@c)[0]/(2*h)))
        if s: out.append((Th,med(s),float(np.ptp(s)/2+.03*abs(med(s))+.02),doi))
    if not out: return None
    Ts=np.array([o[0] for o in out]); y=np.array([o[1] for o in out]); s=np.array([o[2] for o in out])
    if np.ptp(Ts)>=9 and len(out)>=2 and Ts.min()-30<=T<=Ts.max()+30:
        c=np.polyfit(Ts-T,y,1,w=1/s); return float(c[1]),float(np.hypot(med(s),.004*min(abs(Ts-T)))),len(out),';'.join(sorted({o[3] for o in out}))
    i=np.argmin(np.abs(Ts-T)); return float(y[i]),float(np.hypot(s[i],.015*abs(Ts[i]-T))),len(out),out[i][3]
PV=collections.defaultdict(lambda: collections.defaultdict(list))
for r in recs("ncomp=1 and prop='Vapor or sublimation pressure, kPa'"):
    if any('rystal' in p for p in r.phases): continue
    for d in table(r):
        if d['T'] and d['y']>0: PV[r.keys[0]][r.doi].append((d['T'],d['y']))
for r in recs("ncomp=1 and prop like 'Boiling temperature%'"):
    for d in table(r):
        if d['p'] and d['y']: PV[r.keys[0]][r.doi].append((d['y'],d['p']))
def psl(k,T):
    v=[]
    for doi,q in PV.get(k,{}).items():
        a=np.array(q); a=a[np.abs(a[:,0]-T)<=45]
        if len(a)<5 or np.ptp(a[:,0])<15 or a[:,0].min()>T+5 or a[:,0].max()<T-5: continue
        A=np.c_[np.ones(len(a)),1/a[:,0]-1/T,(1/a[:,0]-1/T)**2]; y=np.log(a[:,1]); c,_,_,_=np.linalg.lstsq(A,y,rcond=None); rr=y-A@c
        if np.std(rr)>.03: continue
        v.append(-c[1]*R/1000)
    return (med(v),float(max(.15,np.ptp(v)/2/len(v)**.5 if len(v)>1 else .3)),len(v)) if v else None
rows=[]
for key,v in AZ.items():
    if key not in HE: continue
    T=np.array([z[0] for z in v]); 
    if len(v)<2 or np.ptp(T)<10: continue
    x=np.array([z[1] for z in v]); s=np.array([z[2] for z in v]); fx=[(z[3],z[4],abs(z[0]-np.median(T))) for z in v if z[3] is not None]
    if not fx: continue
    Tm=float(np.average(T,weights=1/s**2)); A=np.c_[np.ones(len(T)),T-Tm]/s[:,None]; c,_,_,_=np.linalg.lstsq(A,x/s,rcond=None); chi=float(np.sum((x/s-A@c)**2)/max(len(T)-2,1)); ss=float(np.sqrt(np.linalg.inv(A.T@A)[1,1]*max(chi,1))); xm=float(c[0]); sl=float(c[1])
    if not .03<xm<.97: continue
    f=med([a for a,b,g in fx]); sf=float(np.hypot(med([b for a,b,g in fx])/len(fx)**.5,(np.ptp([a for a,b,g in fx])/2/len(fx)**.5 if len(fx)>1 else .1*abs(f))))
    h=slope_he(key,xm,Tm); p1,p2=psl(key[0],Tm),psl(key[1],Tm)
    if not h or not p1 or not p2: continue
    L=sl*f*R*Tm*Tm/1000; sL=abs(L)*np.hypot(sf/f,ss/abs(sl) if sl else 0) if sl else abs(ss*f*R*Tm*Tm/1000)
    Q=h[0]-(p1[0]-p2[0]); sQ=float(np.sqrt(h[1]**2+p1[1]**2+p2[1]**2)); rhs=Q/(f*R*Tm*Tm/1000)
    rows.append(['|'.join(key),CMP[key[0]][0],CMP[key[1]][0],half('|'.join(key)),Tm,float(np.ptp(T)),len(v),xm,sl*1000,ss*1000,rhs*1000,f,sf,float(L),float(sL),h[0],h[1],p1[0],p2[0],float(Q),sQ,float(L-Q),float(np.hypot(sL,sQ)),len({z[5] for z in v}),h[3],';'.join(sorted({z[5] for z in v}))])
tsv('R8_azeotrope.tsv','key comp1 comp2 half T T_span n_points x_az dxdT_obs_permK s dxdT_forced_permK f_x s_f left s_left dHEdx s_dHEdx Hv1 Hv2 right s_right d s n_papers doi_HE doi_az'.split(),rows,'kJ/mol; d = R T^2 f_x dx_az/dT - [dHE/dx1 - (Hv1 - Hv2)]')
if __name__=='__main__':
    print(len(curves),'curves',sum(map(len,AZ.values())),'azeotropes in',len(AZ),'systems;',len(rows),'systems with all three sides')
    d=np.array([r[21] for r in rows]); s=np.array([r[22] for r in rows]); summary(d,s,'R8')
    from scipy.stats import spearmanr,pearsonr
    print('obs vs forced slope: r=%.2f'%pearsonr([r[13] for r in rows],[r[19] for r in rows])[0])
    for r in sorted(rows,key=lambda r:-abs(r[21])/r[22])[:45]: print(f"{r[1][:24]:24s}+{r[2][:24]:24s} T={r[4]:.0f}(span {r[5]:.0f}, n{r[6]}/{r[23]}) x={r[7]:.3f} dx/dT obs {r[8]:+.2f}±{r[9]:.2f} forced {r[10]:+.2f} /1000K | L={r[13]:+.1f}±{r[14]:.1f} Q={r[19]:+.1f}±{r[20]:.1f} (HE' {r[15]:+.1f}, dHv {r[17]-r[18]:+.1f}) d={r[21]:+.1f} s={r[22]:.1f}")
