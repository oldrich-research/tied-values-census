"""Second route: APOGEE red clump distances against Gaia DR4 parallax minus published bias, by galactic longitude"""
import csv,glob,sys,numpy as np
sys.path.insert(0,'code')
from fitsread import read
from scipy.optimize import least_squares
f=lambda x: float(x) if x not in('',None) else np.nan
d=read('raw/rc.fits'); D={}
for r in d:
    k=r['APOGEE_ID'].decode().strip()[2:]
    if k not in D: D[k]=(float(r['RC_DIST']),float(r['AK_TARG']),float(r['FE_H']),float(r['LOGG']),float(r['TEFF']))
R=[]
for fn in glob.glob('raw/rc_*.csv'):
    for r in csv.DictReader(open(fn)):
        x=D.get(r['tm']); 
        if x: R.append([*x,f(r['parallax']),f(r['parallax_error']),f(r['tentative_parallax_bias']),f(r['phot_g_mean_mag']),f(r['bp_rp']),f(r['l']),f(r['b']),f(r['ruwe'])])
A=np.array(R); dist,ak,feh,lg,te,p,ep,b,G,col,l,bb,ru=A.T
ok=np.isfinite(A[:,:12]).all(1)&(dist>1)&(dist<8)&(ak<1)&(~(ru>1.4)); print(len(A),'matched',ok.sum(),'used; distances RC_DIST median',np.median(dist[ok]))
pr=1/dist; r=p-b-pr
rs=lambda x:1.4826*np.median(abs(x-np.median(x)))
def z(m,lab,scale=True):
    m=m&ok; 
    if m.sum()<200: return None
    X=pr[m]; y=r[m]; E=np.hypot(ep[m],.05*X)
    fn=lambda q:(y-q[0]-(q[1]*X if scale else 0))/E; o=least_squares(fn,[0.,0.] if scale else [0.],loss='soft_l1'); C=np.linalg.inv(o.jac.T@o.jac); fac=max(1,rs(o.fun)); e=np.sqrt(np.diag(C))*fac
    print(f"{lab:30s} N {m.sum():6d} med AK {np.median(ak[m]):.2f} med r {1e3*np.median(y):6.1f} z {1e3*o.x[0]:6.1f} ± {1e3*e[0]:.1f}"+(f" k {o.x[1]:.4f} ± {e[1]:.4f}" if scale else '')+f" f {rs(o.fun):.2f}"); return 1e3*o.x[0],1e3*e[0]
if __name__=='__main__':
    AC=(l>=120)&(l<240)
    for nm,c in(('all',ok),('AK<0.15',ak<.15),('AK<0.08',ak<.08),('|b|>10',abs(bb)>10)):
        a=z(AC&c,nm+' anticentre'); q=z(~AC&c,nm+' rest')
        if a and q: print('    difference %.1f ± %.1f'%(a[0]-q[0],np.hypot(a[1],q[1])))
    # common scale for all regions
    X=pr[ok]; y=r[ok]; E=np.hypot(ep[ok],.05*X); a_=AC[ok]*1.; fn=lambda q:(y-q[0]-q[1]*a_-q[2]*X)/E; o=least_squares(fn,[0.,0,0],loss='soft_l1'); C=np.sqrt(np.diag(np.linalg.inv(o.jac.T@o.jac)))*max(1,rs(o.fun)); print('common scale: difference %.1f ± %.1f, rest %.1f ± %.1f, k %.4f'%(1e3*o.x[1],1e3*C[1],1e3*o.x[0],1e3*C[0],o.x[2]))
    for lo in range(0,360,30): z((l>=lo)&(l<lo+30),f'l {lo}..{lo+30}')
