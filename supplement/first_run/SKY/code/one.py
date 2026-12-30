"""all Gaia rows of one source: one.py source_id"""
import sys,csv,io
sys.path.insert(0,'code')
from atap import atap
S=sys.argv[1]
def q(s,l):
    if atap(s,'/tmp/q.csv') is None: return
    for r in csv.DictReader(open('/tmp/q.csv')): print('##',l,{k:(v[:11] if k not in('source_id','solution_type','original_solution_types') else v) for k,v in r.items() if v not in('',None) and k not in('correlations','solution_id','bit_index')},'\n')
c="solution_type,period,period_error,eccentricity,eccentricity_error,arg_periastron,arg_periastron_error,t_periastron,semi_amplitude_primary,semi_amplitude_primary_error,center_of_mass_velocity,parallax,rv_n_good_obs_primary,significance,flags"
q(f"select {c},a_thiele_innes,b_thiele_innes,f_thiele_innes,g_thiele_innes,c_thiele_innes,h_thiele_innes from gaiadr3.nss_two_body_orbit where source_id={S}",'DR3 orbit')
q(f"select {c},original_solution_types,inclination,inclination_error,semi_major_axis,semi_major_axis_error,gof from gaiadr4.nss_two_body_orbit where source_id={S}",'DR4 orbit')
q(f"select * from gaiadr4.rvs_two_body_orbit where source_id={S}",'DR4 LIA')
q(f"select radial_velocity,radial_velocity_error,phot_g_mean_mag,bp_rp,parallax,parallax_error,ruwe,ra,dec from gaiadr4.gaia_source where source_id={S}",'DR4 source')
q(f"select radial_velocity,radial_velocity_error,rv_amplitude_robust,rv_nb_transits,ruwe,vbroad,parallax from gaiadr3.gaia_source where source_id={S}",'DR3 source')
q(f"select * from gaiadr4.nss_masses where source_id={S}",'masses')
