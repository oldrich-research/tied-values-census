import sys,numpy as np
sys.argv=['x','all','10']
exec(open('code/r1_strict.py').read().split("if __name__=='__main__'")[0])
B7=np.load('data/asg.npz')['B']; nu=B7[:,3]; l_,b_=B7[:,5],B7[:,6]
st=(F<.03)&(MGc<2)
out=open('data/r1_strict_bins.tsv','w'); out.write('variable\tlo\thi\tN\tmedian_bias_uas\tleft_over_uas(corrected minus geometric)\terr\n')
def z(m,l,lo='',hi=''):
    m=m&sel&giant&(s<.12)&st
    if m.sum()<60: return
    x0,e0,f0=fit(m,free_c=False); x,er,_=fit(m); print(f"{l:22s} N {m.sum():6d} bias {1000*np.median(b[m]):6.1f} | corrected - geometric {-1000*x0[0]:6.1f} ± {1000*e0[0]:.1f} uas | free scale {-1000*x[0]:6.1f} ± {1000*er[0]:.1f}, c {x[1]:.4f} ± {er[1]:.4f}")
    out.write(f"{l.split()[0]}\t{lo}\t{hi}\t{m.sum()}\t{1000*np.median(b[m]):.1f}\t{-1000*x0[0]:.2f}\t{1000*e0[0]:.2f}\n")
z(st,'ALL'); 
for nm,v,bb in(('colour',col,(.95,1.1,1.25,1.4,1.6,1.9,2.3,2.8,5)),('nu_eff',nu,(1.0,1.15,1.25,1.3,1.35,1.4,1.45,1.5,1.6)),('G',G,(5,8,9,10,10.5,11,11.5,12,12.5,13,15)),('ecl_lat',bl,(-90,-60,-40,-20,0,20,40,60,90)),('gal_lat',abs(b_),(0,5,10,20,35,60,90)),('P',P,(10,250,330,400,500,700,1000,1500,2500,1e5))):
    for lo,hi in zip(bb[:-1],bb[1:]): z((v>=lo)&(v<hi),f'{nm} {lo}..{hi}',lo,hi)
# sky octants by galactic longitude
for lo in range(0,360,60): z((l_>=lo)&(l_<lo+60),f'gal_lon {lo}..{lo+60}',lo,lo+60)
out.close()
