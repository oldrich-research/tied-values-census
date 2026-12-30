"""Does the selection (a0/s>=10, K/s>=10, plx/s>=20, f<0.03) by itself make a false parallax error? Simulation on the real catalogue:
truth := smoothed catalogue values with both sides made equal; noise := published errors; same cuts and the same fit."""
import sys,numpy as np
sys.argv=['x','all','10']
exec(open('code/r1_bias.py').read().split("if __name__==")[0])
rng=np.random.default_rng(1)
O=np.char.startswith(T,'SB1')&(MGc<2)&(col>.95)&(ee<.1)&(abs(np.degrees(i)-90)<=60)&(w/ew>=20)&(a/ea>=4)&(K1/eK>=4)&np.isfinite(b)
f_=1.4826*np.median(abs((dc/s)[sel&giant&(MGc<2)]-np.median((dc/s)[sel&giant&(MGc<2)])))
j=np.where(O)[0]; print('parent stars',len(j))
def strict(aa,KK,ii,ww,ea_,eK_,P_,e_):
    fK=1.0361e-7*KK**3*P_*(1-e_**2)**1.5/np.sin(ii)**3; fA=(aa/ww)**3/(P_/365.25)**2; return np.sqrt(fK*fA)<.03
def fitz(d_,w_,s_):
    e_=np.hypot(s_,.03); r=lambda p:(d_-np.log1p(p[0]/w_))/e_; o=least_squares(r,[0.],loss='soft_l1'); r2=lambda p:(d_-np.log1p(p[0]/w_)-p[1])/e_; o2=least_squares(r2,[0.,0.],loss='soft_l1'); return 1e3*o.x[0],1e3*o2.x[0],o2.x[1]
# observed with exactly this code
def one(aa,KK,ii,ww,lab):
    KpS=29.7847*aa/ww*np.sin(ii)/((P[j]/365.25)*np.sqrt(1-e[j]**2)); s_=np.sqrt((ea[j]/aa)**2+(ew[j]/ww)**2+(ei[j]/np.tan(ii))**2+(eK[j]/KK)**2+(c('period_error')[j]/P[j])**2)
    k=(aa/ea[j]>=10)&(KK/eK[j]>=10)&(ww/ew[j]>=20)&(abs(np.degrees(ii)-90)<=60)&strict(aa,KK,ii,ww,ea[j],eK[j],P[j],e[j])&(s_<.12)
    return fitz(np.log(KpS/KK)[k],ww[k],s_[k])+(k.sum(),)
print('observed (z, z with free scale, scale, N):',one(a[j],K1[j],i[j],wc[j],''))
res=[]
for t in range(12):
    # truth: geometric mean of the two sides, errors scaled by the measured f of the class
    m=np.sqrt(Kc[j]*K1[j]); at=a[j]*m/Kc[j]; Kt=K1[j]*m/K1[j]; it=i[j]; wt=wc[j]; h=.84
    # deconvolve: shrink the spread of log(signal) is ignored (parent already broader than the cut)
    ao=at+h*ea[j]*rng.standard_normal(len(j)); Ko=Kt+h*eK[j]*rng.standard_normal(len(j)); io=it+h*ei[j]*rng.standard_normal(len(j)); wo=wt+ew[j]*rng.standard_normal(len(j))
    ok=ao>0; ao=np.where(ok,ao,1e-3); Ko=np.where(Ko>0,Ko,1e-3)
    res.append(one(ao,Ko,io,wo,''))
r=np.array(res); print('simulated, both sides equal: z %.2f±%.2f  z(free) %.2f±%.2f  c %.4f±%.4f  N %.0f'%(r[:,0].mean(),r[:,0].std(),r[:,1].mean(),r[:,1].std(),r[:,2].mean(),r[:,2].std(),r[:,3].mean()))
# companion light: main-sequence companion of mass m2 from f
from numpy import interp
