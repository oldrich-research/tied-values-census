"""R1: photocentre orbit against velocity orbit. argv[1] look|sealed|all"""
import sys,numpy as np
Z=np.load('data/as.npz',allow_pickle=True); K=list(Z['K']); D=Z['D']; T=Z['T']; look=Z['look']; ID=Z['ID']
mode=sys.argv[1] if len(sys.argv)>1 else 'look'
c=lambda k: D[:,K.index(k)]
P,e,a,i,w,K1=c('period'),c('eccentricity'),c('semi_major_axis'),np.radians(c('inclination')),c('parallax'),c('semi_amplitude_primary')
ea,ei,ew,eK=c('semi_major_axis_error'),np.radians(c('inclination_error')),c('parallax_error'),c('semi_amplitude_primary_error')
ee=np.nan_to_num(c('eccentricity_error'))
Kp=29.7847*(a/w)*np.sin(i)/((P/365.25)*np.sqrt(1-e**2)); d=np.log(Kp/K1)
s=np.sqrt((ea/a)**2+(ew/w)**2+(ei/np.tan(i))**2+(eK/K1)**2+(c('period_error')/P)**2)
MG=c('phot_g_mean_mag')+5*np.log10(w/100); col=c('bp_rp')
cut=(a/ea>=10)&(w/ew>=20)&(K1/eK>=10)&(abs(np.degrees(i)-90)<=60)&(ee<.1)&(np.char.startswith(T,'SB1'))
sel={'look':look,'sealed':~look,'all':look|~look}[mode]&cut
giant=(MG<2.5)&(col>.95)
def rs(x): return 1.4826*np.median(abs(x-np.median(x)))
def rep(m,l):
    m=m&sel
    if m.sum()<20: return
    p=d[m]/s[m]; print(f"{l:30s} N {m.sum():6d} med d {np.median(d[m]):7.4f}±{1.2533*rs(d[m])/np.sqrt(m.sum()):.4f} rsd {rs(d[m]):.4f} med s {np.median(s[m]):.4f} med p {np.median(p):6.2f} f {rs(p):.2f} | p>2 {np.mean(p>2):.4f} >3 {np.mean(p>3):.4f} >5 {np.mean(p>5):.5f}")
if __name__=='__main__':
    print(mode,'all',{'look':look,'sealed':~look,'all':look|~look}[mode].sum(),'after cuts',sel.sum())
    rep(cut,'all'); rep(giant,'giants'); rep(~giant,'not giants'); 
    g=giant&(s<.1)
    rep(g,'giants s<0.1')
    for lab,v,b in(('P',P,(10,50,100,200,330,400,600,1000,1500,2000,3000,6e4)),('a0 mas',a,(0,.05,.1,.2,.4,.8,1.6,3.2,100)),('plx',w,(0,.3,.5,.7,1,1.5,2,3,5,200)),('G',c('phot_g_mean_mag'),(0,7,8,9,10,11,12,13,16)),('incl',np.degrees(i),(30,45,60,75,90,105,120,135,150)),('ecc',e,(0,.05,.1,.2,.4,.6,1)),('K',K1,(0,3,5,8,12,20,40,300)),('bp_rp',col,(.95,1.1,1.2,1.3,1.5,1.8,2.5,6)),('MG',MG,(-6,-2,-1,0,.5,1,1.5,2,2.5)),('ecl_lat',c('ecl_lat'),(-90,-60,-30,-10,10,30,60,90)),('gof',c('gof'),(-9,-1,0,1,2,5,50)),('jitter',c('astrometric_jitter'),(-1,1e-9,.01,.02,.05,.1,.5)),('nRV',c('rv_n_good_obs_primary'),(0,15,25,40,60,200))):
        for lo,hi in zip(b[:-1],b[1:]): rep(g&(v>=lo)&(v<hi),f'G {lab} {lo}-{hi}')
