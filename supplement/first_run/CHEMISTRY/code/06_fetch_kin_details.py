"""Detail page (data type, limits, states) of every experimental rate entry in the pairs of R9_kinetics.tsv; cached in raw/kind.json"""
import json,subprocess,re,html,time,os,sys,csv,urllib.parse
sys.path.insert(0,'CHEMISTRY/code')
from r9_kinetics import side,RAW,OUT,rng
f=RAW+'/kind.json'; K=json.load(open(f)) if os.path.exists(f) else {}
rows=[r for r in csv.DictReader((l for l in open(OUT+'/R9_kinetics.tsv') if l[0]!='#'),delimiter='\t')]
ids=[]
for r in rows:
    lo,hi=float(r['T_lo'])-5,float(r['T_hi'])+5
    for t in 'fr':
        for e in side(f'{RAW}/kin/{r["reaction"]}.{t}.html'):
            a,b=rng(e)
            if b>=lo and a<=hi: ids.append(e['id'])
ids=[i for i in dict.fromkeys(ids) if i not in K]; print(len(ids),flush=True)
for n,i in enumerate(ids):
    q=subprocess.run(['curl','-s','-f','-m','60','https://kinetics.nist.gov/kinetics/Detail?id='+urllib.parse.quote(i,safe='/:')],capture_output=True)
    if q.returncode: print('fail',i); continue
    t=re.sub(r'\s+',' ',html.unescape(re.sub('<[^>]+>',' ',q.stdout.decode('utf-8','ignore'))))
    g=lambda k,e:(re.search(k+r'\s*(.*?)\s*'+e,t) or [None,''])[1]
    K[i]=dict(reaction=g('Reaction:','Reaction order'),dtype=g('Data type:',r'(?:Excitation|Analytical|View full|Pressure dep)'),limit='upper limit' in t or 'lower limit' in t,cat=g('Category:','Data type'),expr=g('Rate expression:',r'(?:Bath|Category|Uncertainty|Rate constant)'))
    if n%50==0: json.dump(K,open(f,'w')); print(n,flush=True)
    time.sleep(.6)
json.dump(K,open(f,'w')); print('done',len(K))
