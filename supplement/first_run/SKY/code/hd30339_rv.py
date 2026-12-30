"""HD 30339: orbit from the 33 single Gaia velocities; is K, omega or gamma changing?"""
import csv,re,sys,numpy as np
from scipy.optimize import least_squares
r=[x for x in csv.DictReader(open(sys.argv[1] if len(sys.argv)>1 else 'raw/epoch/hd30339_rv.csv')) if x['rv_validity_flag']=='true' and x['radial_velocity'] not in('','null','NaN')]
t=np.array([float(x['obs_time_rv']) for x in r]); v=np.array([float(x['radial_velocity']) for x in r]); s=np.array([float(x['radial_velocity_error']) for x in r]); vb=np.array([float(x['vbroad'] or 'nan') for x in r])
bc=np.array([float(x['obs_time_bary_corr'] or 0) for x in r])/86400e9; t=t+0*bc
o=np.argsort(t); t,v,s,vb=t[o],v[o],s[o],vb[o]
print('N',len(t),'years',2010+t[0]/365.25,2010+t[-1]/365.25,'v range',v.min(),v.max())
def kep(M,e):
    E=M+e*np.sin(M)
    for _ in range(50): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
t0=np.median(t)
def model(p,free,t=t):
    P,g,K,h,k,T=p[:6]; e=min(np.hypot(h,k),.95); w=np.arctan2(h,k); x=list(p[6:]); y=(t-t0)/365.25
    dK=x.pop(0) if 'K' in free else 0; dw=x.pop(0) if 'w' in free else 0; dg=x.pop(0) if 'g' in free else 0; g2=x.pop(0) if 'q' in free else 0
    nu=kep(2*np.pi*((t-T)/P%1),e); ww=w+dw*y; return g+dg*y+g2*y*y+(K+dK*y)*(np.cos(nu+ww)+e*np.cos(ww))
def fit(free='',P0=15.07774,jit=0.):
    best=None
    for ph in np.arange(0,1,.1):
        for w in(0,2,4):
            p0=[P0,np.median(v),(v.max()-v.min())/2,.3*np.sin(w),.3*np.cos(w),t0+ph*P0]+[0]*len(free)
            try: q=least_squares(lambda p:(v-model(p,free))/np.hypot(s,jit),p0,x_scale=[1e-3,1,1,.1,.1,1]+[.3]*len(free))
            except Exception: continue
            if best is None or q.cost<best.cost: best=q
    C=np.linalg.inv(best.jac.T@best.jac); return best.x,np.sqrt(np.diag(C)),2*best.cost
if __name__=='__main__':
    for free in('','K','w','g','Kw','Kwg'):
        for jit in(0,.25):
            p,ep,c2=fit(free,jit=jit); f=np.sqrt(max(1,c2/(len(t)-len(p)))); e=np.hypot(p[3],p[4]); w=np.degrees(np.arctan2(p[3],p[4]))%360
            print(f"free {free or '-':4s} jit {jit} chi2 {c2:7.1f}/{len(t)-len(p)} P {p[0]:.4f}±{ep[0]*f:.4f} gam {p[1]:.2f}±{ep[1]*f:.2f} K {p[2]:.2f}±{ep[2]*f:.2f} e {e:.3f}±{np.hypot(ep[3],ep[4])*f/1.4:.3f} w {w:.0f} extra/yr",' '.join(f'{a:.3f}±{b*f:.3f}' for a,b in zip(p[6:],ep[6:])))
    p,ep,c2=fit(''); 
    for a in zip(2010+t/365.25,v,s,v-model(p,''),vb): print('%.3f %.2f±%.2f res %.2f vb %.1f'%a)
