import sys; sys.path.insert(0,'code')
from lib import *
h=sys.argv[1]
rows=[r for r in pickle.load(open('data/e7_rows.pkl','rb')) if h=='AB' or half(r['key'])==h]
by=collections.defaultdict(list)
for r in rows: by[(r['name'][:34],r['auth_c'][:14],r['meth_c'][:16],r['doi_c'])].append(r)
X=[]
for k,rs in sorted(by.items(),key=lambda z:z[0][1]):
    bt=collections.defaultdict(list)
    for r in rs: bt[r['T']].append(r)
    dT=[];kT=[];n=[]
    for t,q in bt.items():
        dT.append(q[0]['slope']-np.median([z['forced'] for z in q])); kT.append(np.median([z['kT'] for z in q]))
    d=np.median(dT); c=np.median(kT); e=max(1.25*mad(dT)/np.sqrt(len(dT)),np.median([r['eslope'] for r in rs])/np.sqrt(len(dT)),np.median([r['eforced'] for r in rs]),0.004)
    X.append((k,d,c,e,rs[0]['span'])); print('%-34s %-14s %-16s excess slope %+.3f±%.3f  kT %.3f ratio %+.2f±%.2f span %.0f nT=%d labs=%d %s'%(k[0],k[1],k[2],d,e,c,-d/c,e/c,rs[0]['span'],len(bt),len({r['doi_r'] for r in rs}),k[3]))
f=[x for x in X if 'Flow' in x[0][2]]; print('flow: median ratio',np.median([-x[1]/x[2] for x in f]),'n',len(f)); g=[x for x in X if 'Flow' not in x[0][2]]; print('other',np.median([-x[1]/x[2] for x in g]) if g else None,len(g))
