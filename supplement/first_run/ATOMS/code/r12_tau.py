"""R12 exact identity inside ENSDF: T1/2 = ln2 * tau where the note quotes the mean life. Finds conversion slips."""
import pickle,re,numpy as np
from collections import Counter,defaultdict
ds=pickle.load(open('../work/ensdf.pkl','rb'))
U={'S':1,'MS':1e-3,'US':1e-6,'|MS':1e-6,'NS':1e-9,'PS':1e-12,'FS':1e-15,'AS':1e-18}
n=0;out=[];ok=0;nd=set()
for i,d in enumerate(ds):
    for l in d['levels']:
        m=re.match(r'^([\d.E+-]+)\s*([A-Z]+)$',l['T'].strip())
        if not m or m.group(2) not in U: continue
        try: T=float(m.group(1))*U[m.group(2)]
        except: continue
        txt=' '.join(t.strip() for _,_,t in l['com'])
        q=re.findall(r'\|t\s*(?:=|\|?\?)?\s*(?:is\s*)?=?\s*([\d.]+)\s*(fs|ps|ns|as|\|ms|ms|s)\b',txt)
        if not q: continue
        vals=[float(a)*U[b.upper()] for a,b in q if float(a)>0]
        n+=1; nd.add(i)
        r=[T/v for v in vals]
        if any(abs(x/np.log(2)-1)<.08 for x in r): ok+=1; continue
        one=[v for v,x in zip(vals,r) if abs(x-1)<.02]; two=[v for v,x in zip(vals,r) if abs(x/np.log(2)**2-1)<.05]; inv=[v for v,x in zip(vals,r) if abs(x*np.log(2)-1)<.05]
        k3=[v for v,x in zip(vals,r) if abs(np.log10(x/np.log(2)))>.9 and abs(np.log10(x/np.log(2))-round(np.log10(x/np.log(2))))<.03]
        kind='T=tau' if one else 'T=ln2^2 tau' if two else 'T=tau/ln2' if inv else 'power of ten' if k3 else 'other'
        out.append((kind,d['nuc'],d['id'],l['Es'],l['J'],l['T'],l['dT'],vals[0],round(r[0],3),txt[:200],d['date'],'ADOPTED' in d['id']))
print('levels with quoted mean life',n,'in data sets',len(nd),'consistent',ok); print(Counter(o[0] for o in out))
with open('../work/r12_slips.tsv','w') as f:
    f.write('kind\tnuc\tset\tElev\tJ\tT\tdT\ttau_s\tratio\tnote\tdate\tadopted\n'); [f.write('\t'.join(str(x).replace('\t',' ') for x in o)+'\n') for o in out]
for k in('T=tau','T=ln2^2 tau','T=tau/ln2','power of ten'):
    q=[o for o in out if o[0]==k]; print('##',k,len(q),'adopted:',sum(o[11] for o in q))
    for o in q[:45]: print('  ',o[1],o[2][:34],o[3],o[4],'T1/2=',o[5],o[6],'tau=%.3g s'%o[7],'|',o[9][:130],'|',o[10])
