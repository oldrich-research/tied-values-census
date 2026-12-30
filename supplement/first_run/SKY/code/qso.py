import sys,os
sys.path.insert(0,'code')
from atap import atap
D=144115188075855872
for k in range(48):
    f=f'raw/qso_{k:02d}.csv'
    if os.path.exists(f): continue
    Q=f"select floor(g.l/15) as lb, floor(g.b/5) as bb, floor(g.phot_g_mean_mag) as gm, count(*) as n, sum((g.parallax-g.tentative_parallax_bias)/power(g.parallax_error,2)) as sx, sum(g.parallax/power(g.parallax_error,2)) as sr, sum(1/power(g.parallax_error,2)) as sw, sum(power((g.parallax-g.tentative_parallax_bias)/g.parallax_error,2)) as c2 from gaiadr4.gaia_crf4 as q join gaiadr4.gaia_source as g on g.source_id=q.source_id where q.source_id>={k*D} and q.source_id<{(k+1)*D} and q.in_crf4='true' and abs(g.parallax-g.tentative_parallax_bias)<4*g.parallax_error group by lb,bb,gm"
    if atap(Q,f) is None: print('fail',k)
