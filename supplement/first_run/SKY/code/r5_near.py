"""R5: astrometric against spectroscopic radial velocity, Gaia DR4 nearest stars"""
import csv,numpy as np,collections
R=list(csv.DictReader(open('raw/near.csv')))
f=lambda x: float(x) if x not in('',None) else np.nan
rows=[]
for r in R:
    a,ea,s,es=f(r['rv_astrom']),f(r['rv_astrom_error']),f(r['rv_spect']),f(r['rv_spect_tot_error'])
    if np.isnan(a): continue
    g,c=f(r['grav_shift']),f(r['conv_shift'])
    rows.append((r['common_name'],r['objtype'],r['sptype'],r['multiplicity'],r['model_type'],a,ea,s,es,g,c,r['rv_spect_type'],r['rv_ref'],f(r['accel_tan_snr']),f(r['hg_pma_snr']),f(r['g_mag']),f(r['pm']),f(r['parallax']),f(r['accel_tan']),f(r['persp_accel_tan'])))
print(len(R),'stars',len(rows),'with rv_astrom'); print(collections.Counter(r['rv_spect_type'] for r in R))
for x in sorted(rows,key=lambda x:x[6])[:70]:
    d=x[5]-x[7]; e=np.hypot(x[6],0 if np.isnan(x[8]) else x[8]); print(f"{x[0][:22]:22s} {x[1]:4s} {x[2][:8]:8s} m{x[3]} {x[4]:5s} astr {x[5]:9.2f}±{x[6]:7.2f} spec {x[7]:8.2f}±{x[8]:.2f} g{x[9]:.2f} c{x[10]:.2f} {x[11]:5s} d {d:8.2f} pull {d/e:6.2f} accSNR {x[13]:.1f} pmaSNR {x[14]:.1f}")
d=np.array([x[5]-x[7] for x in rows]); e=np.array([np.hypot(x[6],0 if np.isnan(x[8]) else x[8]) for x in rows]); ok=np.isfinite(d+e); p=(d/e)[ok]
print('N',ok.sum(),'median pull',np.median(p),'scatter',1.4826*np.median(abs(p-np.median(p))),'share>2,3,5',[(abs(p)>k).mean() for k in(2,3,5)])
