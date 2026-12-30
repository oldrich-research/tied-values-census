"""R3: eclipsing stars with an astrometric orbit of the same period: i must be 90 deg"""
import csv,glob,numpy as np
f=lambda x: float(x) if x not in('',None) else np.nan
R=[]
for fn in glob.glob('raw/ecl_ast_*.csv'): R+=list(csv.DictReader(open(fn)))
print(len(R)); out=[]
for r in R:
    rat=f(r['frequency'])*f(r['period']); i_,ei=f(r['inclination']),f(r['inclination_error']); par=f(r['parallax']); a0=f(r['semi_major_axis']); P=f(r['period'])
    out.append((P,rat,i_,ei,(i_-90)/ei,f(r['eccentricity']),a0,f(r['semi_major_axis_error']),par,f(r['significance']),r['solution_type'],r['source_id'],f(r['global_ranking']),f(r['derived_primary_ecl_depth']),f(r['derived_primary_ecl_duration']),f(r['derived_secondary_ecl_depth']),r['model_type'],r.get('semi_amplitude_primary','')))
out.sort()
for o in out: print(f"P {o[0]:8.2f} fP {o[1]:.3f} i {o[2]:6.1f}±{o[3]:4.1f} pull {o[4]:6.1f} e {o[5]:.2f} a0 {o[6]:.3f}±{o[7]:.3f} plx {o[8]:.2f} sig {o[9]:.0f} {o[10]:18s} {o[11]} rank {o[12]:.2f} dep {o[13]:.3f} dur {o[14]:.4f} dep2 {o[15]:.3f} {o[16][:22]}")
