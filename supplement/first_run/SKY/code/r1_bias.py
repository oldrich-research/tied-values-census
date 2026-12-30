"""R1 with the published star-by-star parallax bias removed. look|sealed|all [snr]"""
import sys,csv,glob,os,numpy as np
if not os.path.exists('data/asg.npz'):
    f=lambda x: float(x) if x not in('',None) else np.nan
    B={}
    for fn in glob.glob('raw/asg_[0-9]*.csv'):
        for r in csv.DictReader(open(fn)): B[r['source_id']]=[f(r[k]) for k in('tentative_parallax_bias','parallax','parallax_error','nu_eff_used_in_astrometry','pseudocolour','l','b')]
    ids=np.load('data/as.npz',allow_pickle=True)['ID']; np.savez_compressed('data/asg.npz',B=np.array([B.get(i,[np.nan]*7) for i in ids]))
B=np.load('data/asg.npz')['B']
exec(open('code/r1.py').read().split("if __name__")[0])
from scipy.optimize import least_squares
b=B[:,0]; w0=w.copy(); wc=w0-b
G=c('phot_g_mean_mag'); bl=c('ecl_lat')
Kc=29.7847*(a/wc)*np.sin(i)/((P/365.25)*np.sqrt(1-e**2)); dc=np.log(Kc/K1)
MGc=c('phot_g_mean_mag')+5*np.log10(wc/100)
snr=float(sys.argv[2]) if len(sys.argv)>2 else 10.
cut2=(a/ea>=snr)&(w/ew>=20)&(K1/eK>=snr)&(abs(np.degrees(i)-90)<=60)&(ee<.1)&np.char.startswith(T,'SB1')&np.isfinite(b)
sel={'look':look,'sealed':~look,'all':look|~look}[mode]&cut2
giant=(MGc<2.5)&(col>.95)
def fit(m,free_c=True,sc=0.03,x=wc,y=dc):
    xx=x[m]; yy=y[m]; ee_=np.hypot(s[m],sc)
    def r(p): return (yy-np.log1p(p[0]/xx)-(p[1] if free_c else 0))/ee_
    o=least_squares(r,[0.0,0.0] if free_c else [0.0],loss='soft_l1',f_scale=1.); J=o.jac; C=np.linalg.inv(J.T@J); f_=1.4826*np.median(abs(o.fun-np.median(o.fun)))
    return o.x,np.sqrt(np.diag(C))*max(1,f_),f_
def show(m,l):
    m=m&sel&giant&(s<.12)
    if m.sum()<60: return
    x,er,f_=fit(m); x0,e0,_=fit(m,free_c=False)
    print(f"{l:24s} N {m.sum():6d} med b {1000*np.median(b[m]):6.1f} med d {np.median(dc[m]):7.4f}±{1.25*rs(dc[m])/np.sqrt(m.sum()):.4f} | dz {1000*x[0]:6.1f}±{1000*er[0]:.1f} uas c {x[1]:7.4f}±{er[1]:.4f} | dz(c=0) {1000*x0[0]:6.1f}±{1000*e0[0]:.1f} f {f_:.2f}")
if __name__=='__main__':
    print('bias quantiles',np.nanpercentile(b,[0,5,50,95,100]),'missing',np.isnan(b).sum())
    a1=np.ones(len(P),bool); show(a1,'all giants')
    for nm,v,bb in(('G',G,(5,8,9,10,10.5,11,11.5,12,12.5,13,15)),('col',col,(.95,1.15,1.3,1.5,1.8,2.2,2.6,4)),('ecl lat',bl,(-90,-60,-40,-20,0,20,40,60,90)),('P',P,(10,100,200,330,400,600,1000,1500,2500,6e4)),('ecc',e,(0,.1,.3,.5,1)),('K',K1,(0,3,5,8,12,20,40)),('plx',wc,(0,.3,.4,.5,.6,.8,1,1.5,2,3,5,100)),('a0',a,(0,.1,.2,.4,.8,1.6,3.2,60)),('M_G',MGc,(-6,-2,-1,0,.7,1.5,2.5))):
        for lo,hi in zip(bb[:-1],bb[1:]): show((v>=lo)&(v<hi),f'{nm} {lo}..{hi}')
