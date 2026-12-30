import sys,numpy as np
src=open('code/r1_final.py').read().split("for nm,v,bb in")[0].replace("open('data/r1_strict_bins.tsv','w')","open('/tmp/x.tsv','w')").replace("z(st,'ALL');","")
exec(src); A=(l_>=120)&(l_<240)
def go(st_,l):
    global st; st=st_; print(l); z(A,'anticentre'); z(~A,'rest')
    m1=A&sel&giant&(s<.12)&st; m2=~A&sel&giant&(s<.12)&st
    a1,e1,_=fit(m1,free_c=False); a2,e2,_=fit(m2,free_c=False); b1,g1,_=fit(m1); b2,g2,_=fit(m2); print('   difference %.1f ± %.1f | free scale %.1f ± %.1f'%(-1e3*(a1[0]-a2[0]),1e3*np.hypot(e1[0],e2[0]),-1e3*(b1[0]-b2[0]),1e3*np.hypot(g1[0],g2[0])))
if __name__=='__main__':
    go((F<.03)&(MGc<2),'strict class (where it was found)'); go((F>=.03)&(F<.08)&(MGc<2),'TEST set f .03-.08'); go((F>=.03)&(F<.08)&(MGc<1),'  same, M_G<1')
    st=(F<.08)&(MGc<2); 
    for lo in range(0,360,30): z((l_>=lo)&(l_<lo+30),f'gal_lon {lo}..{lo+30}',lo,lo+30)
    # fit dipole/quadrupole
    m=sel&giant&(s<.12)&st; L=np.radians(l_[m]); Bq=np.radians(b_[m]); 
    X=np.c_[np.ones(m.sum()),np.cos(Bq)*np.cos(L),np.cos(Bq)*np.sin(L),np.sin(Bq)]; y=-(dc[m]+.002)*wc[m]*1e3; W=1/np.hypot(s[m],.03)/wc[m]; 
    for _ in range(6):
        p,*_x=np.linalg.lstsq(X*W[:,None],y*W,rcond=None); r=(y-X@p)*W; W=np.where(abs(r)<4*1.48*np.median(abs(r)),W,0)
    C=np.linalg.inv((X*W[:,None]).T@(X*W[:,None])); print('dipole of (published correction minus geometry), uas: const %.1f, X(centre) %.1f, Y(l=90) %.1f, Z(north) %.1f'%tuple(p),'±',np.sqrt(np.diag(C)).round(1))
