"""R1: fit d = ln(1+z/plx) + c on giants; robust; look half; bins of G, colour, latitude, period"""
import sys,numpy as np
sys.argv=[sys.argv[0]]+sys.argv[1:]
exec(open('code/r1.py').read().split("if __name__")[0])
from scipy.optimize import least_squares
G=c('phot_g_mean_mag'); bl=c('ecl_lat')
def fit(m,free_c=True,sc=0.03):
    x=w[m]; y=d[m]; e=np.hypot(s[m],sc)
    def r(p): return (y-np.log1p(p[0]/x)-(p[1] if free_c else 0))/e
    o=least_squares(r,[0.03,0.0] if free_c else [0.03],loss='soft_l1',f_scale=1.)
    J=o.jac; C=np.linalg.inv(J.T@J); f=1.4826*np.median(abs(o.fun-np.median(o.fun)))
    return o.x,np.sqrt(np.diag(C))*max(1,f),f
def show(m,l,**k):
    m=m&sel&giant&(s<.12)
    if m.sum()<60: return
    x,e,f=fit(m,**k); print(f"{l:26s} N {m.sum():6d} z {1000*x[0]:7.1f}±{1000*e[0]:.1f} uas  "+(f"c {x[1]:7.4f}±{e[1]:.4f}" if len(x)>1 else '')+f" f {f:.2f}")
a1=np.ones(len(P),bool)
show(a1,'all giants'); show(a1,'all giants, c=0',free_c=False)
for lo,hi in((5,8),(8,9),(9,10),(10,10.5),(10.5,11),(11,11.5),(11.5,12),(12,12.5),(12.5,13),(13,15)): show((G>=lo)&(G<hi),f'G {lo}-{hi}')
for lo,hi in((.95,1.15),(1.15,1.3),(1.3,1.5),(1.5,1.8),(1.8,2.2),(2.2,4)): show((col>=lo)&(col<hi),f'col {lo}-{hi}')
for lo,hi in((-90,-60),(-60,-40),(-40,-20),(-20,0),(0,20),(20,40),(40,60),(60,90)): show((bl>=lo)&(bl<hi),f'ecl lat {lo}..{hi}')
for lo,hi in((10,100),(100,200),(200,330),(330,400),(400,600),(600,1000),(1000,1500),(1500,2500),(2500,60000)): show((P>=lo)&(P<hi),f'P {lo}-{hi}')
for lo,hi in((0,.1),(.1,.3),(.3,.5),(.5,1)): show((e>=lo)&(e<hi),f'ecc {lo}-{hi}')
for lo,hi in((0,3),(3,5),(5,8),(8,12)): show((K1>=lo)&(K1<hi),f'K {lo}-{hi}')
for lo,hi in((-6,-1),(-1,0),(0,.7),(.7,1.5),(1.5,2.5)): show((MG>=lo)&(MG<hi),f'M_G {lo}..{hi}')
