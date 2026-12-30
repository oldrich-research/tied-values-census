import pickle,re
from collections import Counter
ds=pickle.load(open('../work/ensdf.pkl','rb'))
c=Counter();ex=[];flags=Counter();n=0
for d in ds:
    i=d['id'].upper()
    if not any(k in i for k in('B- DECAY','EC DECAY','B+ DECAY','IT DECAY')) : continue
    for l in d['levels']:
        for g in l['g']:
            n+=1; flags[g['flag']]+=1
            for rt,cont,t in g['com']:
                if 'RI$' in t or 'I|g' in t or 'branch' in t.lower():
                    k=re.sub(r'[\d.{}+\-]+','#',t)[:46]; c[k]+=1
print(n,flags.most_common(30))
for k,v in c.most_common(70): print(v,k)
