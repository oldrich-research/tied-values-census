"""Freezing lines of ionic crystals that are not in the ThermoML set (ILThermo binary sets), one request after another."""
import json,subprocess,time,os,csv,collections
d1=json.load(open('raw/il1.json'))['res']; d2=json.load(open('raw/il2.json'))['res']
fus={r[8] for r in d1 if r[2]=='Enthalpy of transition or fusion' and 'Liquid' in r[3] and 'rystal' in r[3]}
seen={r['crystal'] for r in csv.DictReader((l for l in open('CHEMISTRY/data/R5_joint.tsv') if l[0]!='#'),delimiter='\t')}
sle=[r for r in d2 if r[2] in('Equilibrium temperature','Composition at phase equilibrium') and 'rystal' in r[3] and 'intercomp' not in r[3]]
c=collections.defaultdict(set)
for r in sle:
    for nm,o in ((r[8],r[9]),(r[9],r[8])):
        if nm in fus: c[nm].add(o)
new={k for k,v in c.items() if k not in seen and len(v)>=3}
S=[r for r in sle if r[8] in new or r[9] in new]; print(len(new),len(S),flush=True); os.makedirs('raw/iln',exist_ok=True)
for n,r in enumerate(S):
    f=f'raw/iln/{r[0]}.json'
    if os.path.exists(f): continue
    for t in range(3):
        q=subprocess.run(['curl','-s','-f','-m','60','https://ilthermo.boulder.nist.gov/ILT2/ilset?set='+r[0]],capture_output=True)
        if q.returncode==0:
            x=json.loads(q.stdout); x['_row']=r; json.dump(x,open(f,'w')); break
        time.sleep(2)
    time.sleep(.1)
print('done')
