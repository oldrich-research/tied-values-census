"""SEAL 4: sky pattern of the parallax correction on new objects (Orbital + line-integral K)"""
import csv,glob,sys,numpy as np
from scipy.optimize import least_squares
f=lambda x: float(x) if x not in('',None) else np.nan
R={}
for fn in glob.glob('raw/lia_[0-9]*.csv'):
    for r in csv.DictReader(open(fn)): R[r['source_id']]=r
R=list(R.values()); old=set(np.load('data/as.npz',allow_pickle=True)['ID']); print(len(R),'rows; already in the first sample:',sum(r['source_id'] in old for r in R)); R=[r for r in R if r['source_id'] not in old]
c=lambda k: np.array([f(r[k]) for r in R])
P,e,a,w,K,b,G,col,l,bb=c('period'),c('eccentricity'),c('semi_major_axis'),c('parallax'),c('semi_amplitude_primary'),c('tentative_parallax_bias'),c('phot_g_mean_mag'),c('bp_rp'),c('l'),c('b'); i=np.radians(c('inclination'))
ea,ew,eK,ei,ee=c('semi_major_axis_error'),c('parallax_error'),c('semi_amplitude_primary_error'),np.radians(c('inclination_error')),c('eccentricity_error')
wc=w-b; Kp=29.7847*a/wc*np.sin(i)/((P/365.25)*np.sqrt(1-e*e)); d=np.log(Kp/K); MG=G+5*np.log10(wc/100)
s=np.sqrt((ea/a)**2+(ew/w)**2+(ei/np.tan(i))**2+(eK/K)**2+(c('period_error')/P)**2)
fg=np.sqrt(1.0361e-7*K**3*P*(1-e*e)**1.5/np.sin(i)**3*(a/wc)**3/(P/365.25)**2)
base=(a/ea>=10)&(K/eK>=10)&(w/ew>=20)&(abs(np.degrees(i)-90)<=60)&(np.nan_to_num(ee)<.1)&(MG<2)&(col>.95)&(fg<.03)&(s<.12)
rs=lambda x:1.4826*np.median(abs(x-np.median(x)))
def z(m,l_):
    m=m&base; x=wc[m]; y=d[m]; E=np.hypot(s[m],.03); 
    def fit(fr): 
        r=lambda p:(y-np.log1p(p[0]/x)-(p[1] if fr else 0))/E; o=least_squares(r,[0.,0.] if fr else [0.],loss='soft_l1'); C=np.linalg.inv(o.jac.T@o.jac); return o.x,np.sqrt(np.diag(C))*max(1,rs(o.fun)),rs(o.fun)
    a_,ea_,f_=fit(0); b_,eb_,_=fit(1); print(f"{l_:26s} N {m.sum():5d} med plx {np.median(x):.2f} corrected - geometric {-1e3*a_[0]:6.1f} ± {1e3*ea_[0]:.1f} | free scale {-1e3*b_[0]:6.1f} ± {1e3*eb_[0]:.1f} c {b_[1]:.4f} ± {eb_[1]:.4f} f {f_:.2f}"); return -1e3*a_[0],1e3*ea_[0],-1e3*b_[0],1e3*eb_[0]
print('new stars after cuts',base.sum()); z(np.ones(len(P),bool),'ALL new')
A=(l>=120)&(l<240); p=z(A,'anticentre 120..240'); q=z(~A,'rest'); print('difference %.1f ± %.1f (free scale %.1f ± %.1f)'%(p[0]-q[0],np.hypot(p[1],q[1]),p[2]-q[2],np.hypot(p[3],q[3])))
for lo in range(0,360,60): z((l>=lo)&(l<lo+60),f'  l {lo}..{lo+60}')
