import csv,numpy as np
f=float; T={}
for r in csv.DictReader(open('raw/fog/data/state.csv')):
    if r['terminus_type']: T.setdefault(r['glacier_id'],set()).add(r['terminus_type'])
R=[r for r in csv.DictReader(open('data/r6_glaciers.tsv'),delimiter='\t')]
known={'HANSBREEN','KRONEBREEN','KONGSVEGEN','NORDENSKIOELDBREEN','JOHNSONS','HURD','MELVILLE SOUTH ICE CAP'}
calv=lambda r: bool(T.get(r['glacier_id'],set())&{'marine','lake','shelf'}) or r['name'] in known
rs=lambda x:1.4826*np.median(abs(np.array(x)-np.median(x)))
print('calving or lake',sum(map(calv,R)),'median diff',np.median([f(r['diff']) for r in R if calv(r)]))
skip={'PLACE','ARGENTIERE'}
L=[r for r in R if not calv(r) and r['name'] not in skip and f(r['area_km2'])==f(r['area_km2'])]
def m(s,l):
    x=[f(r['diff']) for r in s]
    if len(x)>4: print(f"{l:44s} N {len(x):3d} median {np.median(x):6.3f} ± {1.25*rs(x)/len(x)**.5:.3f} negative {sum(a<0 for a in x)}")
print('land-terminating, database slips removed:'); m(L,'all')
w=lambda r:f(r['winter_balance']); a=lambda r:f(r['area_km2'])
for lo,hi in((0,.5),(.5,2),(2,5),(5,20),(20,1e5)): m([r for r in L if lo<=a(r)<hi],f'area {lo}-{hi} km2'); 
for lo,hi in((-1,.5),(.5,.8),(.8,1.2),(1.2,2),(2,9)): m([r for r in L if lo<=w(r)<hi],f'winter balance {lo}-{hi}')
for A0,A1 in((0,2),(2,1e5)):
    m([r for r in L if w(r)<.8 and A0<=a(r)<A1],f'dry, area {A0}-{A1}'); m([r for r in L if w(r)>=.8 and A0<=a(r)<A1],f'snowy, area {A0}-{A1}')
K=[r for r in L if np.isfinite(w(r))]; y=np.array([f(r['diff']) for r in K]); s=np.hypot([f(r['err']) for r in K],.15)
X=np.array([[1,min(w(r),2.5)-1,np.log10(max(a(r),.05))] for r in K]); W=1/s
for _ in range(30):
    b,*_=np.linalg.lstsq(X*W[:,None],y*W,rcond=None); r_=(y-X@b)/s; W=1/s*np.minimum(1,2/np.maximum(abs(r_),1e-9))**.5
C=np.linalg.inv((X*W[:,None]).T@(X*W[:,None])); print('N',len(K),'robust: at 1 m winter and 1 km2, per m winter, per tenfold area',b.round(3),'±',np.sqrt(np.diag(C)).round(3))
