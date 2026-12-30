"""Fetch ILThermo (NIST SRD 147, state 2026-07) pure-IL datasets, one request after another."""
import json,os,sys,time,subprocess,collections
d=json.load(open('raw/il1.json'))['res']
P={'Speed of sound':'u','Heat capacity at constant pressure':'cp','Heat capacity at vapor saturation pressure':'cp','Density':'rho','Thermal conductivity':'lam','Thermal diffusivity':'a','Isothermal compressibility':'kT','Isobaric coefficient of volume expansion':'alpha'}
by=collections.defaultdict(lambda: collections.defaultdict(list))
for r in d:
    if r[2] in P and 'iquid' in r[3]: by[r[4]][P[r[2]]].append((r[0],r[7]))
want=[]
for k,v in by.items():
    if (v['u'] and v['cp'] and v['rho']) or (v['lam'] and v['cp'] and v['rho'] and v['a']):
        for p in v: want+= [(s,p) for s,n in v[p]]
    elif v['u'] and any(n>=15 for s,n in v['rho']): 
        want+=[(s,'u') for s,n in v['u']]+[(s,'rho') for s,n in v['rho'] if n>=15]
print(len(want),collections.Counter(p for s,p in want),flush=True)
n=0
for s,p in want:
    f=f'raw/ilt/{s}.json'
    if os.path.exists(f): continue
    for t in range(3):
        try:
            b=subprocess.run(['curl','-s','-f','-m','60','https://ilthermo.boulder.nist.gov/ILT2/ilset?set='+s],capture_output=True,check=True).stdout; json.loads(b); open(f,'wb').write(b); break
        except Exception as e: err=e; time.sleep(3)
    else: print('fail',s,err,flush=True)
    n+=1
    if n%200==0: print(n,flush=True)
    time.sleep(0.12)
print('done')
