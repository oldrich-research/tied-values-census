import sys,os,numpy as np
sys.path.insert(0,'code')
from fitsread import read
from atap import atap
d=read('raw/rc.fits'); ids=[x.decode().strip() for x in d['APOGEE_ID']]; u=sorted({x[2:] for x in ids if x.startswith('2M')}); print(len(ids),len(u),list(d.dtype.names)[:60])
n=1800
for k in range(0,len(u),n):
    o=f'raw/rc_{k//n:02d}.csv'
    if os.path.exists(o): continue
    L=','.join("'"+x+"'" for x in u[k:k+n])
    atap(f"select t.original_ext_source_id as tm,g.source_id,g.parallax,g.parallax_error,g.tentative_parallax_bias,g.phot_g_mean_mag,g.bp_rp,g.l,g.b,g.ruwe from gaiadr3.tmass_psc_xsc_best_neighbour as t join gaiadr4.gaia_source as g on g.source_id=t.source_id where t.original_ext_source_id in ({L})",o)
