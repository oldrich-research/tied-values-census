import sys,csv
sys.path.insert(0,'code')
from atap import atap
ids=[l.split('\t')[0] for l in open('data/r1_forbidden.tsv')][1:]
atap(f"select * from gaiadr4.rvs_two_body_orbit where source_id in ({','.join(ids)})",'raw/fail_lia.csv')
atap(f"select source_id,solution_type,period,eccentricity,semi_major_axis,semi_major_axis_error,inclination,parallax,semi_amplitude_primary from gaiadr4.nss_two_body_orbit where source_id in ({','.join(ids)}) and solution_type<>'AstroSpectroSB1'",'raw/fail_other.csv')
atap(f"select source_id,m1,m2,m2_lower,fluxratio,fluxratio_lower,combination_method,m1_ref from gaiadr4.nss_masses where source_id in ({','.join(ids)})",'raw/fail_mass.csv')
