"""R1: stars on the forbidden side (K_phot > K_spec) after the parallax correction; all stars, both halves"""
import sys,numpy as np
sys.argv=['x','all','10']
exec(open('code/r1_bias.py').read().split("if __name__==")[0])
m=sel; q=dc/s
f0=1.4826*np.median(abs(q[m&(giant)]-np.median(q[m&giant])))
print('N',m.sum(),'share K_phot>K_spec by >2,3,4,5 s',[(np.mean(q[m]>k)).round(5) for k in(2,3,4,5)],'gauss',.0228,.00135,3.2e-5,3e-7)
for nm,g in(('giants',giant),('others',~giant)):
    print(nm,(m&g).sum(),[(int(np.sum(q[m&g]>k))) for k in(2,3,4,5,8)],[(int(np.sum(q[m&g]<-k))) for k in(2,3,4,5,8)])
bad=m&(q>4)&(dc>3*.05)
print('failures',bad.sum())
O=Z['O']; import collections
print(collections.Counter(O[bad])); print(collections.Counter(O[m]).most_common(6))
print('by flags',collections.Counter(c('flags')[bad]).most_common(6))
def share(v,bb,l):
    for lo,hi in zip(bb[:-1],bb[1:]):
        k=m&(v>=lo)&(v<hi)
        if k.sum()>50: print(f'  {l} {lo}..{hi}: {bad[k].sum()} of {k.sum()} = {1e3*bad[k].mean():.2f} per mille; >3s {1e3*np.mean(q[k]>3):.2f}')
share(P,(10,50,100,200,300,330,400,500,700,1000,1500,2500,1e5),'P'); share(MGc,(-6,-1,1,2.5,4,5,6,8,10,14),'MG'); share(col,(-.3,.4,.7,.9,1.1,1.4,1.8,2.5,6),'col'); share(e,(0,.05,.1,.2,.4,.6,.8,1),'ecc'); share(G,(5,8,9,10,11,12,13,16),'G'); share(K1,(0,3,5,8,12,20,40,300),'K')
o=np.argsort(-q*bad)[:min(60,bad.sum())]
print('ID P e i a0 plxc K1 Kphot d s q G col MG gof nRV O')
for j in o: print(ID[j],f'{P[j]:.1f} {e[j]:.2f} {np.degrees(i[j]):.0f} {a[j]:.3f} {wc[j]:.3f} {K1[j]:.2f}±{eK[j]:.2f} {Kc[j]:.2f} {dc[j]:.2f} {s[j]:.3f} {q[j]:.1f} G{G[j]:.1f} {col[j]:.2f} M{MGc[j]:.1f} gof{c("gof")[j]:.1f} n{int(c("rv_n_good_obs_primary")[j])}',O[j].replace('ScanAngle','SA').replace('Orbital','Orb'), 'plx/sig',round(w[j]/ew[j]))
np.savez('/tmp/r1fail.npz',bad=bad)
with open('data/r1_forbidden.tsv','w') as f:
    f.write('source_id\tP_d\te\ti_deg\ta0_mas\tplx_corr_mas\tK_spec\tK_spec_err\tK_phot\tln_ratio\terr\tpull\tG\tbp_rp\tM_G\torig\n')
    for j in np.argsort(-q*bad)[:bad.sum()]: f.write(f'{ID[j]}\t{P[j]:.3f}\t{e[j]:.4f}\t{np.degrees(i[j]):.2f}\t{a[j]:.4f}\t{wc[j]:.4f}\t{K1[j]:.3f}\t{eK[j]:.3f}\t{Kc[j]:.3f}\t{dc[j]:.4f}\t{s[j]:.4f}\t{q[j]:.2f}\t{G[j]:.2f}\t{col[j]:.3f}\t{MGc[j]:.2f}\t{O[j]}\n')
