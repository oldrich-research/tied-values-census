"""Split Gaia epoch RVS spectra into a part moving with the orbit and a part at rest.
usage: disent.py source_id P e omega_deg T_peri(rel 2017.5,d) K_spec K_phot"""
import sys,csv,os,numpy as np
sys.path.insert(0,'code'); csv.field_size_limit(10**8)
from dlink import get
def arr(s): return np.array([float(v) if v not in('NaN','null','','NULL') else np.nan for v in s.strip('()').split(',')])
def load(S):
    f=f'raw/epoch/sp_{S}.csv'
    if not os.path.exists(f): get(S,'EPOCH_SPECTRUM_RVS',f)
    R=[]
    for r in csv.DictReader(open(f)):
        F,E=arr(r['flux']),arr(r['flux_error'])
        if np.isfinite(F).sum()>800 and r['is_contaminated']!='true': R.append((float(r['obs_time_rv']),F,E))
    R.sort(key=lambda x:x[0]); return np.array([r[0] for r in R]),np.array([r[1] for r in R]),np.array([r[2] for r in R])
def rv(S):
    f=f'raw/epoch/rv_{S}.csv'
    if not os.path.exists(f): get(S,'EPOCH_PARAMETERS_RVS_SINGLE',f)
    r=[x for x in csv.DictReader(open(f)) if x['radial_velocity'] not in('','null','NaN')]
    return np.array([[float(x['obs_time_rv']),float(x['radial_velocity']),float(x['radial_velocity_error']),float(x['vbroad'] or 'nan'),float(x['rad_vel_bary_corr'] or 0)] for x in r])
def orb(t,P,e,w,T):
    M=2*np.pi*((t-2739.375-T)/P%1); E=M+e*np.sin(M)
    for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.cos(nu+w)+e*np.cos(w)
if __name__=='__main__':
    S=sys.argv[1]; t,F,E=load(S); print(len(t),F.shape,'med S/N',np.nanmedian(F/E)); V=rv(S); print(V[:4])
    # frame test: correlate epoch spectra with each other
    lam=np.linspace(846,870,F.shape[1]); 
    print('nan edges',np.isnan(F).mean(0).nonzero()[0][:5],np.isnan(F).mean(0).nonzero()[0][-5:]); m=np.nanmean(F,0); print('deepest at',lam[np.argsort(m)[:6]])
