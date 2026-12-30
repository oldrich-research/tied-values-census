"""violators and controls: refined two-star fit with errors; controls: hot stars with |d|<0.05 in the same colour/G range"""
import sys,numpy as np
sys.path.insert(0,'code')
import disent2 as D2
from disent2 import *
from scipy.optimize import minimize
def fit2(S):
    r=run(S); f=lambda p: chi2(r['D'],r['sg'],[r['g']+p[0]*r['o'],r['g']-p[1]*r['o']],r['dv'],r['N'])[0]
    m=minimize(f,[max(r['best'][1],1),max(r['best'][2],1)],method='Nelder-Mead',options=dict(xatol=.05,fatol=.5)); K1,K2=m.x
    dof=2*297*(len(r['o'])-2); sc=m.fun/dof; h=1.; H=np.array([[ (f([K1+h,K2])-2*m.fun+f([K1-h,K2])), (f([K1+h,K2+h])-f([K1+h,K2-h])-f([K1-h,K2+h])+f([K1-h,K2-h]))/4],[0,(f([K1,K2+h])-2*m.fun+f([K1,K2-h]))]]); H[1,0]=H[0,1]
    try: C=np.linalg.inv(H/2)*sc; e=np.sqrt(np.diag(C))
    except Exception: e=[np.nan,np.nan]
    c1=r['k1'][2]; print(f"   -> two stars: K1 {K1:.1f}±{e[0]:.1f} K2 {K2:.1f}±{e[1]:.1f} q {K1/K2:.2f} | dchi2/extra parameter {(c1-m.fun)/sc/594:.2f} (1 = nothing gained) | rest model {(c1-r['k2'][2])/sc/594:.2f}",flush=True)
if __name__=='__main__':
    for S in sys.argv[1:]:
        try: fit2(S)
        except Exception as ex: print(S,'ERR',repr(ex),flush=True)
