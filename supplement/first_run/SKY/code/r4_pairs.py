"""R4: central force and third law in Gaia DR4 resolved pairs. LOOK half only unless argv[1]=='all'/'sealed'."""
import csv,sys,hashlib,numpy as np
mode=sys.argv[1] if len(sys.argv)>1 else 'look'
R=list(csv.DictReader(open('raw/pairs.csv')))
f=lambda x: float(x) if x not in('',None) else np.nan
look=lambda s: hashlib.sha256(s.encode()).digest()[0]<128
if mode!='all': R=[r for r in R if look(r['source_id'])==(mode=='look')]
def rs(x): x=x[np.isfinite(x)]; return 1.4826*np.median(abs(x-np.median(x)))
c=lambda k: np.array([f(r[k]) for r in R])
dec=np.radians(c('dec_primary'))
x=c('ra_diff')*3.6e6; y=c('dec_diff')*3.6e6   # mas, secondary - primary (ra_diff with or without cos dec: tested below)
sep=c('separation')
for lab,xx in(('with cos',x*np.cos(dec)),('plain',x)): print(lab,'sep check median |ratio-1|',np.nanmedian(abs(np.hypot(xx,y)/sep-1)),np.nanpercentile(abs(np.hypot(xx,y)/sep-1),90))
x=x if np.nanmedian(abs(np.hypot(x,y)/sep-1))<np.nanmedian(abs(np.hypot(x*np.cos(dec),y)/sep-1)) else x*np.cos(dec)
ax,ay=c('acceleration_ra_diff'),c('acceleration_dec_diff'); eax,eay=c('acceleration_ra_diff_error'),c('acceleration_dec_diff_error')
px,py=c('acceleration_ra_primary'),c('acceleration_dec_primary'); epx,epy=c('acceleration_ra_primary_error'),c('acceleration_dec_primary_error')
vx,vy=c('pmra_diff'),c('pmdec_diff')
s=np.hypot(x,y); ux,uy=-x/s,-y/s          # unit vector pointing inward (B to A)
ar=ax*ux+ay*uy; L=np.sign(x*vy-y*vx)      # sense of motion (+ counter-clockwise in x,y)
tx,ty=-y/s,x/s                              # tangential, counter-clockwise
at=(ax*tx+ay*ty)*L                          # along the orbital motion
ear=np.sqrt((eax*ux)**2+(eay*uy)**2); eat=np.sqrt((eax*tx)**2+(eay*ty)**2)
snr=np.hypot(ar,at)/np.hypot(ear,eat)*np.sqrt(2)
th=np.degrees(np.arctan2(at,ar)); eth=np.degrees(eat/np.hypot(ar,at))
# rotation: orbital angular speed
om=np.degrees(abs(x*vy-y*vx)/s**2)          # deg / yr
typ=np.array([r['solution_type'][12:] for r in R]); par=c('parallax'); jit=c('astrometric_jitter'); sepau=c('separation_au')
ok=(eth<15)&np.isfinite(th)
print(mode,'N all',len(R),'eth<15:',ok.sum(),'types',{t:int((typ[ok]==t).sum()) for t in set(typ)})
p=th/eth
def rep(m,l):
    m=m&ok
    if m.sum()<5: return
    q=p[m]; print(f"{l:34s} N {m.sum():5d} med th {np.median(th[m]):7.2f}  robust sd {rs(th[m]):6.2f} med eth {np.median(eth[m]):5.2f} med p {np.median(q):6.2f} f {rs(q):5.2f} >2,3,5: {np.mean(abs(q)>2):.3f} {np.mean(abs(q)>3):.3f} {np.mean(abs(q)>5):.3f} outward {np.mean(abs(th[m])>90):.3f} mean at/ar(w) {np.sum(at[m]/eat[m]**2)/np.sum(abs(ar[m])/eat[m]**2):.4f}±{1/np.sqrt(np.sum(ar[m]**2/eat[m]**2)):.4f}")
rep(ok,'all'); 
for t in('Acceleration','Jerk'): rep(typ==t,t)
for a,b in((0,200),(200,400),(400,800),(800,1600),(1600,5000)): rep((sep>=a)&(sep<b),f'sep {a}-{b} mas')
for a,b in((0,.1),(.1,.3),(.3,1),(1,3),(3,10),(10,100)): rep((om>=a)&(om<b),f'omega {a}-{b} deg/yr')
for a,b in((0,5),(5,10),(10,20),(20,50),(50,1000)): rep((par>=a)&(par<b),f'parallax {a}-{b}')
rep(L>0,'counter-clockwise'); rep(L<0,'clockwise')
# in absolute sky frame, without orbital sense
th2=th*L; print('unsigned-by-orbit median twist (counter-clockwise +)',np.median(th2[ok]))
np.savez('/tmp/r4.npz',th=th,eth=eth,ok=ok)
