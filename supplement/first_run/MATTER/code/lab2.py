"""P1 on new objects: laboratory offset from pure liquids -> binary mixtures."""
import sys; sys.path.insert(0,'code')
from lib import *
from scipy import stats as st
import e1_sum, unicodedata
AU=pickle.load(open('data/authors.pkl','rb'))
def labname(doi):
    a=AU.get(doi,([''],))[0]; s=a[-1] if a else ''
    return re.sub(r'\s*\[.*','',s).strip()
def canon(l): # surname + first initial
    m=re.match(r'([^,]+),\s*(\w)',l); return (m.group(1)+' '+m.group(2)) if m else l
if __name__!="__main__": sys.exit if False else None
o=e1_sum.objs(e1_sum.rows); L=collections.defaultdict(list)
for x in o:
    for p in x['per']:
        if p[1]<0.05 and abs(p[0])<0.12: L[canon(labname(p[3][0]))].append((x['key'],p[0]))
rows=[r for r in pickle.load(open('data/e1m_rows.pkl','rb')) if abs(r['delta'])<0.3 and r['ekT']<0.05]
M=collections.defaultdict(lambda: collections.defaultdict(list))
for r in rows: M[canon(labname(r['doi_r']))][(r['key'],r['doi_r'])].append(r['delta'])
X=[]
for l,d in M.items():
    v=[np.median(q) for q in d.values()]
    ks=collections.defaultdict(list)
    for k,z in L.get(l,[]): ks[k].append(z)
    if len(ks)>=2: X.append((l,np.median([np.median(z) for z in ks.values()]),len(ks),np.median(v),len(v)))
for x in sorted(X,key=lambda x:x[1]): print('%-22s pure %+.4f (%d liquids)  mixtures %+.4f (%d)'%x)
a=np.array([x[1] for x in X]); b=np.array([x[3] for x in X]); print(len(X),'pearson',st.pearsonr(a,b),'spearman',st.spearmanr(a,b)); print('slope through data',np.polyfit(a,b,1))
allm=[np.median(q) for d in M.values() for q in d.values()]; print('mixtures n',len(allm),'median %.4f mad %.4f'%(np.median(allm),mad(allm)))
