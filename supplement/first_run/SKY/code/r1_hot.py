import sys,numpy as np
sys.argv=['x','all','10']
exec(open('code/r1_bias.py').read().split("if __name__==")[0])
q=dc/s; m=sel
fg=np.sqrt(1.0361e-7*K1**3*P*(1-e**2)**1.5/np.sin(i)**3*(a/wc)**3/(P/365.25)**2)
bad=(q>4)&(dc>.12)
print('share of forbidden (q>4,d>.12) per mille by colour and G, main sequence and subgiants (not giants)')
Gb=((5,8),(8,9),(9,10),(10,11),(11,12),(12,16)); cb=((-.3,.2),(.2,.4),(.4,.6),(.6,.8),(.8,1),(1,1.5),(1.5,3))
print('colour      '+' '.join(f'{x}-{y:<12}' for x,y in Gb))
for lo,hi in cb:
    print(f'{lo:4}-{hi:<4}',' '.join('%5.1f (%4d/%5d) '%(1e3*bad[k].mean() if k.sum() else 0,bad[k].sum(),k.sum()) for k in [m&(col>=lo)&(col<hi)&(G>=a_)&(G<b_) for a_,b_ in Gb]))
print('by mass function (companion mass) for colour <0.6'); 
for lo,hi in((0,.003),(.003,.01),(.01,.03),(.03,.06),(.06,.1),(.1,.2),(.2,.5),(.5,5)):
    k=m&(col<.6)&(fg>=lo)&(fg<hi); k2=m&(col>=.6)&(col<1)&~giant&(fg>=lo)&(fg<hi)
    if k.sum()>20: print(f'  f {lo}-{hi}: hot N {k.sum():5d} med d {np.median(dc[k]):.4f}±{1.25*rs(dc[k])/k.sum()**.5:.4f} forb {1e3*bad[k].mean():.1f}  | solar N {k2.sum():5d} med d {np.median(dc[k2]):.4f}±{1.25*rs(dc[k2])/max(k2.sum(),1)**.5:.4f} forb {1e3*bad[k2].mean():.1f}')
print('strict hot: K-side spread')
# phase of the excess: does it depend on period -> line separation?
for lo,hi in((10,50),(50,200),(200,500),(500,1000),(1000,3000)):
    k=m&(col<.6)&(P>=lo)&(P<hi)&(fg<.1); print(f'  P {lo}-{hi} hot N {k.sum()} med d {np.median(dc[k]):.4f}±{1.25*rs(dc[k])/k.sum()**.5:.4f} forb {1e3*bad[k].mean():.1f}')
for lo,hi in((0,5),(5,8),(8,12),(12,20),(20,40)):
    k=m&(col<.6)&(K1>=lo)&(K1<hi)&(fg<.1); print(f'  K {lo}-{hi} hot N {k.sum()} med d {np.median(dc[k]):.4f}±{1.25*rs(dc[k])/max(1,k.sum())**.5:.4f} forb {1e3*bad[k].mean():.1f}')
np.savetxt('/tmp/hot_ids.txt',[int(x) for x in ID[np.where(bad&m&(col<.65)&(G<9.6))[0]]],fmt='%d')
