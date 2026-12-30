import sys,os
sys.path.insert(0,'code')
from atap import atap
D=144115188075855872
rng=[int(x) for x in sys.argv[1:]] or range(48)
for k in rng:
    f=f'raw/wp_{k:02d}.csv'
    if os.path.exists(f): continue
    Q=f"select p.source_id,p.source_id_secondary,p.separation,p.solution_type,a.parallax as p1,a.parallax_error as e1,a.tentative_parallax_bias as b1,a.phot_g_mean_mag as g1,a.bp_rp as c1,b.parallax as p2,b.parallax_error as e2,b.tentative_parallax_bias as b2,b.phot_g_mean_mag as g2,b.bp_rp as c2,a.l,a.b from gaiadr4.nss_resolved_pair as p join gaiadr4.gaia_source as a on a.source_id=p.source_id join gaiadr4.gaia_source as b on b.source_id=p.source_id_secondary where p.source_id>={k*D} and p.source_id<{(k+1)*D} and p.separation>1500 and a.phot_g_mean_mag<12.6 and a.bp_rp>0.95 and b.phot_g_mean_mag>12.6 and b.phot_g_mean_mag<18 and b.parallax_error<0.08 and a.parallax_error<0.05"
    if atap(Q,f) is None: print('fail',k,flush=True)
