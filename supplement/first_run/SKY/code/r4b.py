"""R4 continued: clipped mean twist and third law, for pairs whose line turns faster than a limit"""
import csv,sys,hashlib,numpy as np
mode=sys.argv[1] if len(sys.argv)>1 else 'look'
R=list(csv.DictReader(open('raw/pairs.csv')))
f=lambda x: float(x) if x not in('',None) else np.nan
look=lambda s: hashlib.sha256(s.encode()).digest()[0]<128
if mode!='all': R=[r for r in R if look(r['source_id'])==(mode=='look')]
c=lambda k: np.array([f(r[k]) for r in R])
dec=np.radians(c('dec_primary')); x=c('ra_diff')*3.6e6*np.cos(dec); y=c('dec_diff')*3.6e6
s=np.hypot(x,y); vx,vy=c('pmra_diff'),c('pmdec_diff'); ax,ay=c('acceleration_ra_diff'),c('acceleration_dec_diff'); eax,eay=c('acceleration_ra_diff_error'),c('acceleration_dec_diff_error')
px,py=c('acceleration_ra_primary'),c('acceleration_dec_primary'); epx,epy=c('acceleration_ra_primary_error'),c('acceleration_dec_primary_error')
L=np.sign(x*vy-y*vx); om=np.degrees(abs(x*vy-y*vx)/s**2)
ar=-(ax*x+ay*y)/s; at=(-ax*y+ay*x)/s*L; ear=np.hypot(eax*x,eay*y)/s; eat=np.hypot(eax*y,eay*x)/s
par=c('parallax'); typ=np.array([r['solution_type'][12:] for r in R])
def wm(q,e,lab,k=4,extra=0.):
    m=np.isfinite(q+e); q,e=q[m],np.hypot(e[m],extra)
    for _ in range(30):
        w=1/e**2; mu=np.sum(w*q)/w.sum(); sc=max(1,1.4826*np.median(abs((q-mu)/e))); keep=abs(q-mu)<k*e*sc
        if keep.all(): break
        q,e=q[keep],e[keep]
    print(f"  {lab:46s} N {len(q):4d} of {m.sum():4d} mean {mu:8.5f} ± {sc/np.sqrt(w.sum()):.5f}  scatter/err {sc:.2f}"); return mu
for lo,hi in((.3,1),(1,3),(3,100),(1,100)):
    m=(om>=lo)&(om<hi)&(ar/ear>5)
    print('omega',lo,hi); wm((at/ar)[m],(eat/ar)[m],'twist at/ar (rad, + along motion)')
    j=m&(typ=='Acceleration'); wm((at/ar)[j],(eat/ar)[j],'   acceleration type only')
    # third law: component of acc_A perpendicular to acc difference
    aA=np.hypot(ax,ay); perp=(px*ay-py*ax)/aA; eperp=np.hypot(epx*ay,epy*ax)/aA
    B=-(px*ax+py*ay)/aA**2; eB=np.hypot(epx*ax,epy*ay)/aA**2
    g=m&(eB<0.1); wm((perp*L/aA)[g],(eperp/aA)[g],'third law: sideways part of acc_A / acc_rel')
    print('   mass share of B: median',np.median(B[g]),'outside 0..1 beyond 3 sigma',np.sum((B[g]+3*eB[g]<0)|(B[g]-3*eB[g]>1)),'of',g.sum())
