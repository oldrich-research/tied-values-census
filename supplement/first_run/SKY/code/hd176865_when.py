import sys,datetime as dt,numpy as np
sys.path.insert(0,'code')
from disent import orb
Z=np.load('data/as.npz',allow_pickle=True); K=list(Z['K']); j=list(Z['ID']).index('6421459209741707136'); d=dict(zip(K,Z['D'][j])); B=np.load('data/asg.npz')['B'][j]
e=d['eccentricity']; w=np.radians(d['arg_periastron']); P=d['period']; plx=d['parallax']-B[0]
Kp=29.7847*d['semi_major_axis']/plx*np.sin(np.radians(d['inclination']))/((P/365.25)*np.sqrt(1-e*e)); s=np.sqrt((d['semi_major_axis_error']/d['semi_major_axis'])**2+(d['parallax_error']/plx)**2+(np.radians(d['inclination_error'])/np.tan(np.radians(d['inclination'])))**2+(e*d['eccentricity_error']/(1-e*e))**2)
print('K_phot %.2f ± %.2f, K_spec %.2f, V %.1f ra %.4f dec %.4f P %.4f±%.4f'%(Kp,Kp*s,d['semi_amplitude_primary'],d['phot_g_mean_mag'],d['ra'],d['dec'],P,d['period_error']))
base=dt.datetime(2010,1,1); t=np.arange((dt.datetime(2027,1,1)-base).days,(dt.datetime(2027,7,20)-base).days,.05); o=orb(t,P,e,w,d['t_periastron']); g=d['center_of_mass_velocity']
v1=g+31.5*o; v2=g-57.2*o; ds=abs(v1-v2); k=[i for i in range(1,len(t)-1) if ds[i]>ds[i-1] and ds[i]>=ds[i+1] and ds[i]>40]
print([(str(base+dt.timedelta(days=float(t[i])))[:13],'v1 %.0f v2 %.0f'%(v1[i],v2[i])) for i in k],'phase error d %.2f'%(d['period_error']*(t[0]-2739)/P))
m=lambda a,b:1.0361e-7*(1-e*e)**1.5*(a+b)**2*P/np.sin(np.radians(d['inclination']))**3
print('masses',m(31.5,57.2)*57.2,m(31.5,57.2)*31.5)
