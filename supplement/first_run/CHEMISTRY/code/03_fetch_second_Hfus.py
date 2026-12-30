"""Second, independent heats of fusion: ILThermo (ionic liquids) and NIST WebBook condensed-phase tables (molecular crystals). One request after another."""
import json,subprocess,time,os,csv,re,sys,urllib.parse
which=sys.argv[1]
if which=='il':
    d=[r for r in json.load(open('raw/il1.json'))['res'] if r[2]=='Enthalpy of transition or fusion']; os.makedirs('raw/ilf',exist_ok=True)
    for r in d:
        f=f'raw/ilf/{r[0]}.json'
        if os.path.exists(f): continue
        for t in range(3):
            q=subprocess.run(['curl','-s','-f','-m','60','https://ilthermo.boulder.nist.gov/ILT2/ilset?set='+r[0]],capture_output=True)
            if q.returncode==0:
                x=json.loads(q.stdout); x['_name']=r[8]; x['_ref']=r[1]; json.dump(x,open(f,'w')); break
            time.sleep(2)
        time.sleep(.1)
else:
    os.makedirs('raw/wb',exist_ok=True); D='CHEMISTRY/data/R5_joint.tsv'
    rows=[r for r in csv.DictReader((l for l in open(D) if l[0]!='#'),delimiter='\t') if r['class']=='mol']
    for r in rows:
        f=f"raw/wb/{r['key']}.html"
        if os.path.exists(f): continue
        q=subprocess.run(['curl','-s','-L','-m','60','https://webbook.nist.gov/cgi/cbook.cgi?'+urllib.parse.urlencode({'Name':r['crystal'],'Units':'SI','Mask':'4'})],capture_output=True); open(f,'wb').write(q.stdout); time.sleep(1)
print('done',which)
