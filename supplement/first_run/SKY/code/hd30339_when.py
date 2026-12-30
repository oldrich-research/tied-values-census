"""dates in 2027 when HD 30339 must be fast: decides between K=13.2 and K=5.94"""
import sys,datetime as dt,numpy as np
sys.path.insert(0,'code'); sys.argv=['x']
from hd30339_rv import *
p,ep,c2=fit(''); P0=15.0777363; T=p[5]; T=T+np.round((t0-T)/p[0])*p[0]; q=p.copy(); q[0]=P0; q[5]=T
base=dt.datetime(2010,1,1); tt=np.arange((dt.datetime(2027,1,1)-base).days,(dt.datetime(2027,1,1)-base).days+62,.05); v=model(q,'',tt); 
k=[i for i in range(1,len(v)-1) if v[i]>v[i-1] and v[i]>v[i+1]]
print('gamma %.2f K %.2f e %.3f'%(p[1],p[2],np.hypot(p[3],p[4])),'peaks:',[(str(base+dt.timedelta(days=float(tt[i])))[:16],v[i].round(1)) for i in k],'phase error days: %.2f'%(2.6e-4*(tt[0]-t0)/P0))
print('Keck orbit would reach at most',13.42+5.94*(1+.25*np.cos(np.radians(43))),'km/s')
m1=1.16; f_=1.0361e-7*p[2]**3*P0*(1-(p[3]**2+p[4]**2))**1.5
from scipy.optimize import brentq
for inc in(90,65.6,65.6-4.6,65.6+4.6): print('i',inc,'m2 = %.3f Msun'%brentq(lambda m:(m*np.sin(np.radians(inc)))**3/(m1+m)**2-f_,.01,1))
