import pickle,re,csv
from collections import Counter
ds=pickle.load(open('../work/ensdf.pkl','rb')); rows=[];c=Counter()
for n,d in enumerate(ds):
    if not re.search(r'\bA DECAY',d['id'].upper()): continue
    gen=' '.join(t for rt,_,t in d['com'] if rt=='A')
    A=int(re.match(r'\d+',d['nuc']).group(0))
    for l in d['levels']:
        if l['E'] is None or re.search('[A-Z]',l['Es']): continue
        for a in l['a']:
            if a['E'] is None or not a['dE']: continue
            t=' '.join(x for _,_,x in a['com']); 
            rows.append([n,d['nuc'],d['id'],A+4,l['Es'],l['E'],l['dE'] if l['E']>0 else 0,l['J'],a['E'],a['dE'],a['IA'] if a['IA'] is not None else '',a['HF'],a['flag'],a['q'],t[:300],gen[:400],d['ref'],d['date'],len(l['g'])]); c[n]+=1
H='ds nuc id Ap Els EL dEL J Ea dEa IA HF flag q com gen ref date ng'.split()
with open('../work/alpha.tsv','w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(H); w.writerows([[str(x).replace('\t',' ') for x in r] for r in rows])
print(len(rows),'alphas in',len(c),'datasets; with >=2:',sum(1 for v in c.values() if v>1),sum(v for v in c.values() if v>1))
k=Counter(re.sub(r'[\d.]+','#',r[14])[:70] for r in rows if r[14]); print(k.most_common(25)); k=Counter(re.sub(r'[\d.]+','#',r[15])[:110] for r in rows if r[15]); print(k.most_common(25))
