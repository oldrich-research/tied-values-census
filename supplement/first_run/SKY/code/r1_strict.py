"""R1, strict class: giants whose companion mass from the orbit is so small that its light is negligible.
f = m2^3/(m1+m2)^2 from K,P,e,i (velocity side only, so the selection uses K: tested with the astrometric f as well)"""
import sys,numpy as np
exec(open('code/r1_bias.py').read().split("if __name__==")[0])
fK=1.0361e-7*K1**3*P*(1-e**2)**1.5/np.sin(i)**3
fA=(a/wc)**3/(P/365.25)**2          # photocentre mass function
useA=len(sys.argv)>3 and sys.argv[3]=='A'
fg=np.sqrt(fK*fA)                    # neutral to an error of either side
F=fg
def rep2(m,l,free=True):
    m=m&sel&giant&(s<.12)
    if m.sum()<40: return
    x0,e0,f0=fit(m,free_c=False); x,er,_=fit(m)
    # maximal companion light: MS star of 0.45 Msun has M_G=9.3
    print(f"{l:24s} N {m.sum():6d} med b {1000*np.median(b[m]):6.1f} med plx {np.median(wc[m]):.2f} med d {np.median(dc[m]):8.4f}±{1.25*rs(dc[m])/np.sqrt(m.sum()):.4f} f {f0:.2f} | dz(c=0) {1000*x0[0]:6.1f}±{1000*e0[0]:.1f} | dz {1000*x[0]:6.1f}±{1000*er[0]:.1f} c {x[1]:7.4f}±{er[1]:.4f}")
if __name__=='__main__':
    print(mode,'snr',snr)
    for lo,hi in((0,.001),(.001,.003),(.003,.01),(.01,.02),(.02,.03),(.03,.05),(.05,.08),(.08,.12),(.12,.2),(.2,.4),(.4,1),(1,10)): rep2((F>=lo)&(F<hi),f'f {lo}..{hi}')
    st=(F<.03)&(MGc<2)
    rep2(st,'STRICT f<.03 MG<2'); rep2((F<.03)&(MGc<0),'f<.03 MG<0'); rep2((F<.03)&(MGc>=0)&(MGc<1),'f<.03 MG 0..1'); rep2((F<.03)&(MGc>=1)&(MGc<2),'f<.03 MG 1..2')
    for nm,v,bb in(('G',G,(5,8,9,10,11,12,13,15)),('col',col,(.95,1.2,1.35,1.5,1.7,2,2.4,4)),('ecl lat',bl,(-90,-60,-40,-20,0,20,40,60,90)),('P',P,(10,200,330,400,600,1000,1500,2500,6e4)),('ecc',e,(0,.05,.1,.2,.3,.5,1)),('plx',wc,(0,.3,.4,.6,.8,1,1.5,2,3,100)),('a0',a,(0,.1,.2,.4,.8,1.6,60)),('incl',abs(np.degrees(i)-90),(0,15,30,45,60)),('nRV',c('rv_n_good_obs_primary'),(0,20,30,40,60,200)),('nAL',c('astrometric_n_good_obs_al'),(0,500,700,1000,3000))):
        for lo,hi in zip(bb[:-1],bb[1:]): rep2(st&(v>=lo)&(v<hi),f'{nm} {lo}..{hi}')
