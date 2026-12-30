import csv,glob,hashlib,numpy as np
f=lambda x: float(x) if x not in('',None) else np.nan
K=['period','period_error','eccentricity','eccentricity_error','arg_periastron','t_periastron','semi_major_axis','semi_major_axis_error','inclination','inclination_error','parallax','parallax_error','semi_amplitude_primary','semi_amplitude_primary_error','semi_amplitude_secondary','semi_amplitude_secondary_error','center_of_mass_velocity','significance','gof','flags','rv_n_good_obs_primary','astrometric_n_good_obs_al','astrometric_jitter','phot_g_mean_mag','bp_rp','ra','dec','ecl_lat','pos_ascending_node','arg_periastron_error','t_periastron_error','center_of_mass_velocity_error']
seen=set();D=[];ID=[];T=[];O=[]
for fn in sorted(glob.glob('raw/as_[0-9]*.csv')):
    for r in csv.DictReader(open(fn)):
        if r['source_id'] in seen: continue
        seen.add(r['source_id']); ID.append(r['source_id']); T.append(r['solution_type'][-3:]+r['subtype'][:1]); O.append(r['original_solution_types']); D.append([f(r[k]) for k in K])
D=np.array(D); look=np.array([hashlib.sha256(s.encode()).digest()[0]<128 for s in ID])
np.savez_compressed('data/as.npz',ID=np.array(ID),T=np.array(T),O=np.array(O),D=D,K=np.array(K),look=look)
print(D.shape,look.sum(),{t:T.count(t) for t in set(T)})
for i,k in enumerate(K): print(k,np.isnan(D[:,i]).sum(),np.nanpercentile(D[:,i],[0,5,50,95,100]))
