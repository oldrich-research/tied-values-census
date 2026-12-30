"""R1b: K from ground-based orbits (SB9) against K_phot (Gaia astrometry) and K_spec (RVS)"""
import sys,csv,numpy as np
sys.argv=['x','all','10']
exec(open('code/r1_bias.py').read().split("if __name__==")[0])
fl=lambda x: float(x) if x.strip() not in('',) else np.nan
def tsv(fn):
    L=[l.rstrip('\n').split('\t') for l in open(fn) if not l.startswith('#') and l.strip()]
    h=L[0]; return [dict(zip(h,x)) for x in L[3:]]
def sexa(s,h): 
    p=s.split(); sg=-1 if p[0].startswith('-') else 1; return sg*(abs(float(p[0]))+float(p[1])/60+(float(p[2]) if len(p)>2 else 0)/3600)*(15 if h else 1)
M={}
for r in tsv('raw/sb9_main.tsv'):
    try: M[r['Seq'].strip()]=(sexa(r['RAJ2000'],1),sexa(r['DEJ2000'],0),r['Name'].strip(),r['Sp1'].strip(),r['Sp2'].strip(),fl(r['mag1']))
    except Exception: pass
Or=tsv('raw/sb9_orb.tsv'); print('SB9 systems',len(M),'orbits',len(Or))
ra,de=c('ra'),c('dec'); o=np.argsort(de); des=de[o]
rows=[]
for r in Or:
    s=r['Seq'].strip()
    if s not in M: continue
    a0_,d0=M[s][:2]; lo,hi=np.searchsorted(des,[d0-.006,d0+.006]); k=o[lo:hi]
    if len(k)==0: continue
    sep=np.hypot((ra[k]-a0_+180)%360-180,0)*np.cos(np.radians(d0)); sep=np.hypot(sep,de[k]-d0)*3600; j=np.argmin(sep)
    if sep[j]>15: continue
    P9=fl(r['Per']); K9=fl(r['K1']); 
    if not P9>0 or not K9>0: continue
    rows.append((k[j],s,P9,fl(r['e']),K9,fl(r['e_K1']),fl(r['K2']),fl(r['Grade']),r['Ref'].strip(),M[s][2],M[s][3],sep[j]))
print('matched orbit rows',len(rows),'systems',len({r[1] for r in rows}))
cutA=(a/ea>=10)&(w/ew>=20)&(abs(np.degrees(i)-90)<=60)&(ee<.1)&np.char.startswith(T,'SB1')
same=[r for r in rows if abs(r[2]/P[r[0]]-1)<.02 and cutA[r[0]]]
print('same period and astrometric cuts',len(same),'systems',len({r[1] for r in same}))
R=[]
for r in same:
    j=r[0]; e9=r[5] if r[5]>0 else .03*r[4]
    sA=np.sqrt((ea[j]/a[j])**2+(ew[j]/w[j])**2+(ei[j]/np.tan(i[j]))**2)
    R.append((np.log(Kc[j]/r[4]),np.hypot(sA,e9/r[4]),np.log(K1[j]/r[4]),np.hypot(eK[j]/K1[j],e9/r[4]),j,r))
R=np.array([x[:4] for x in R]),R
Q,Rr=R; j_=np.array([x[4] for x in Rr]); sb2=np.array([np.isfinite(x[5][6]) for x in Rr]); g=giant[j_]
for nm,m_ in(('all',np.ones(len(Q),bool)),('giants',g),('not giants',~g),('blue bp_rp<.6',col[j_]<.6),('SB9 SB2',sb2),('strict f<.03 giants',g&(1.0361e-7*K1**3*P*(1-e**2)**1.5/np.sin(i)**3<.03)[j_])):
    if m_.sum()<5: continue
    for lab,a_,b_ in(('phot/ground',0,1),('RVS/ground',2,3)):
        q=Q[m_,a_]; s_=Q[m_,b_]; p=q/s_; print(f"{nm:22s} {lab:12s} N {m_.sum():4d} med {np.median(q):7.4f}±{1.25*rs(q)/np.sqrt(len(q)):.4f} rsd {rs(q):.3f} f {rs(p):.2f} >3 {np.mean(p>3):.3f} <-3 {np.mean(p<-3):.3f}")
print('forbidden side against the ground: K_phot > K_ground')
for x in sorted(Rr,key=lambda x:-x[0]/x[1])[:25]:
    j=x[4]; r=x[5]; print(ID[j],r[9],r[10],f'P {P[j]:.1f}/{r[2]:.1f} e {e[j]:.2f}/{r[3]:.2f} Kground {r[4]:.2f}±{r[5]:.2f} K_RVS {K1[j]:.2f}±{eK[j]:.2f} K_phot {Kc[j]:.2f} pull {x[0]/x[1]:.1f} grade {r[7]} {r[8]} K2 {r[6]} col {col[j]:.2f} O {O[j] if "O" in globals() else ""}')
bad=np.load('/tmp/r1fail.npz')['bad']
print('internal failures that have a ground orbit:')
for r in rows:
    if bad[r[0]]:
        j=r[0]; print(ID[j],r[9],r[10],f'P {P[j]:.2f}/{r[2]:.2f} K_RVS {K1[j]:.2f}±{eK[j]:.2f} K_phot {Kc[j]:.2f} Kground {r[4]:.2f}±{r[5]:.2f} K2 {r[6]} e {e[j]:.2f}/{r[3]:.2f} {r[8]}')
