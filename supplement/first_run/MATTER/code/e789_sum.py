import sys; sys.path.insert(0,'code')
from lib import *
h=sys.argv[1]
print('--- E7 (relative slope of cp per 100 MPa)')
rows=[r for r in pickle.load(open('data/e7_rows.pkl','rb')) if half(r['key'])==h or h=='AB']
by=collections.defaultdict(list)
for r in rows: by[(r['name'],r['auth_c'],r['doi_c'])].append(r)
D=[]
for k,rs in sorted(by.items()):
    a=np.median([r['slope'] for r in rs]); b=np.median([r['forced'] for r in rs]); ea=np.median([r['eslope'] for r in rs]); 
    lab=collections.defaultdict(list)
    for r in rs: lab[r['doi_r']].append(r['forced'])
    L=[np.median(v) for v in lab.values()]
    D.append(a-b); print('%-40s %-14s cp slope %+.4f(%.4f) forced %+.4f [%s] e%.4f nT=%d'%(k[0][:40],k[1][:14],a,ea,b,' '.join('%+.3f'%x for x in L),np.median([r['eforced'] for r in rs]),len({r['T'] for r in rs})),k[2])
print('median diff',np.median(D),'MADs',mad(D))
print('--- E8')
rows=[r for r in pickle.load(open('data/e8_rows.pkl','rb')) if half(r['key'])==h or h=='AB']
by=collections.defaultdict(list)
for r in rows: by[(r['name'],r['auth_a'],r['meth_a'],r['doi_a'])].append(r)
D=[]
for k,rs in sorted(by.items()):
    lab=collections.defaultdict(list)
    for r in rs: lab[(r['auth_l'][:8],r['doi_l'])].append(r['delta'])
    L=[np.median(v) for v in lab.values()]; D.append(np.median(L)); print('%-32s %-14s %-16s d=%+.3f labs=%s T=%.0f'%(k[0][:32],k[1][:14],k[2][:16],np.median(L),' '.join('%s%+.2f'%(q[0],np.median(v)) for q,v in list(lab.items())[:8]),np.median([r['T'] for r in rs])),k[3])
print('median',np.median(D),mad(D))
print('--- E9')
rows=[r for r in pickle.load(open('data/e9_rows.pkl','rb')) if half(r['key'])==h or h=='AB']
D=[]
for r in sorted(rows,key=lambda r:(r['name'],r['doi_h'])):
    D.append(r['cpE']-r['dHdT']); print('%-50s %-12s dH/dT=%+.2f(%.2f) cpE=%+.2f(%.2f) own%d diff=%+.2f HE=%.0f T=%.0f span=%.0f nT=%d %s | %s %s'%(r['name'][:50],r['auth_h'][:12],r['dHdT'],r['e1'],r['cpE'],r['e2'],r['own'],D[-1],r['HE'],r['T'],r['span'],r['nT'],r['doi_h'],r['auth_c'][:12],r['doi_c']))
print('median',np.median(D),mad(D))
