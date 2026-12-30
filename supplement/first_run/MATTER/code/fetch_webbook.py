"""Fetch NIST WebBook phase-change pages by InChIKey (polite: 2 threads), store gz."""
import sqlite3,urllib.request,gzip,os,time,sys
from concurrent.futures import ThreadPoolExecutor
c=sqlite3.connect('data/tml.db')
q="select distinct keys from ds where nc=1 and (prop='Vapor or sublimation pressure, kPa' or prop='Molar enthalpy of vaporization or sublimation, kJ/mol' or prop='Boiling temperature at pressure P, K')"
keys=[r[0] for r in c.execute(q)]
q="select distinct keys from ds where nc=1 and prop='Molar enthalpy of transition or fusion, kJ/mol'"
k2=[r[0] for r in c.execute(q)]
keys+= [k for k in k2 if k not in set(keys)]
keys=[k for k in keys if len(k)==27]
def get(k):
    f='raw/wb/%s.html.gz'%k
    if os.path.exists(f): return 0
    u='https://webbook.nist.gov/cgi/cbook.cgi?InChI=%s&Units=SI&Mask=4'%k
    for t in range(3):
        try:
            b=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0 research'}),timeout=60).read()
            open(f+'.tmp','wb').write(gzip.compress(b)); os.rename(f+'.tmp',f); time.sleep(0.5); return 1
        except Exception as e:
            time.sleep(5*(t+1)); err=e
    print('FAIL',k,err,flush=True); return -1
print(len(keys),flush=True)
n=0
with ThreadPoolExecutor(3) as p:
    for r in p.map(get,keys):
        n+=1
        if n%200==0: print(n,time.strftime('%H:%M:%S'),flush=True)
print('done',flush=True)
