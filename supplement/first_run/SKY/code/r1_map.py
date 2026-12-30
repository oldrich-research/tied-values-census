"""geometric parallax zero point of bright giants over the sky; one constant for the companion light of the class f>=0.03"""
import sys; exec(open('code/r1_sky.py').read().split("if __name__=='__main__':")[0])
m=sel&giant&(s<.12)&(F<.08)&(MGc<2); x=wc[m]; y=dc[m]; E=np.hypot(s[m],.03); h=(F[m]>=.03)*1.; L=l_[m]; Bm=b_[m]; pub=b[m]*1e3
def zz(k):
    fn=lambda q:(y[k]-np.log1p(q[0]/x[k])-C0*h[k])/E[k]; o=least_squares(fn,[0.],loss='soft_l1'); f_=max(1,1.4826*np.median(abs(o.fun-np.median(o.fun)))); return -1e3*o.x[0],1e3*np.sqrt(1/np.sum(o.jac**2))*f_
# class constant from all sky
o=least_squares(lambda q:(y-np.log1p(q[0]/x)-q[1]*h)/E,[0.,0.],loss='soft_l1'); C0=o.x[1]; print('constant for f>=0.03: %.4f'%C0,'stars',m.sum())
print('published bias / geometric bias (uas), |b|<15 and |b|>=15'); T=open('data/parallax_bias_map.tsv','w'); T.write('l_lo\tl_hi\tb_class\tN\tpublished_bias_uas\tgeometric_bias_uas\terr\tpublished_minus_geometric... = overshoot of the correction\terr\n')
for lo in range(0,360,30):
    s_=f'l {lo:3d}-{lo+30:3d}'
    for nm,q in(('|b|<15',abs(Bm)<15),('|b|>=15',abs(Bm)>=15)):
        k=(L>=lo)&(L<lo+30)&q; z_,e_=zz(k); p_=np.median(pub[k]); s_+=f'   {nm} N {k.sum():5d} published {p_:6.1f} geometric {p_+z_:6.1f} ± {e_:.1f} (overshoot {z_:5.1f})'; T.write(f'{lo}\t{lo+30}\t{nm}\t{k.sum()}\t{p_:.1f}\t{p_+z_:.1f}\t{e_:.1f}\t{z_:.1f}\t{e_:.1f}\n')
    print(s_)
T.close()
def dip(k,lab):
    q0=np.zeros(4); X=np.c_[np.ones(k.sum()),np.cos(np.radians(Bm[k]))*np.cos(np.radians(L[k])),np.cos(np.radians(Bm[k]))*np.sin(np.radians(L[k])),np.sin(np.radians(Bm[k]))]
    fn=lambda q:(y[k]-np.log1p(X@q*-1e-3/x[k])-C0*h[k])/E[k]; o=least_squares(fn,q0,loss='soft_l1',x_scale=[1,1,1,1]); C=np.sqrt(np.diag(np.linalg.inv(o.jac.T@o.jac))); print(lab,'overshoot = %.1f + dipole (to centre %.1f, to l=90 %.1f, to north pole %.1f) uas'%tuple(o.x),'±',C.round(1),'amplitude %.1f towards l=%.0f b=%.0f'%(np.linalg.norm(o.x[1:]),np.degrees(np.arctan2(o.x[2],o.x[1]))%360,np.degrees(np.arcsin(o.x[3]/np.linalg.norm(o.x[1:])))))
dip(np.ones(m.sum(),bool),'all'); lk=look[m]; dip(lk,'LOOK half'); dip(~lk,'SEALED half'); dip(h==0,'strict class'); dip(h==1,'f .03-.08')
