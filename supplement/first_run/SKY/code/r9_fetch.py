"""DR4 orbit rows (spectroscopic kinds) for every SB9 star with a Gaia id"""
import sys,csv
sys.path.insert(0,'code')
from atap import atap
ids={}
for l in open('raw/sb9_alias.tsv'):
    if l.startswith('#'): continue
    x=l.rstrip('\n').split('\t')
    if len(x)>2 and 'GAIADR3' in x[2]: ids.setdefault(x[2].split()[-1],x[1].strip())
print(len(ids)); L=sorted(ids); csv.writer(open('data/sb9_gaia_ids.csv','w')).writerows([(k,v) for k,v in ids.items()])
c="source_id,solution_type,original_solution_types,period,period_error,eccentricity,eccentricity_error,arg_periastron,arg_periastron_error,t_periastron,t_periastron_error,semi_amplitude_primary,semi_amplitude_primary_error,semi_amplitude_secondary,semi_amplitude_secondary_error,center_of_mass_velocity,center_of_mass_velocity_error,inclination,inclination_error,semi_major_axis,semi_major_axis_error,parallax,parallax_error,rv_n_good_obs_primary,significance,gof,flags,conf_spectro_period"
for k in range(0,len(L),1000):
    atap(f"select {c} from gaiadr4.nss_two_body_orbit where source_id in ({','.join(L[k:k+1000])})",f'raw/sb9dr4_{k//1000}.csv')
