"""R2 strength against lifetime, first 2+ states"""
from common import *
import pickle,re
from collections import defaultdict
ds=pickle.load(open('../work/ensdf.pkl','rb')); AD={}
for d in ds:
    if d['id'].upper().startswith('ADOPTED LEVELS'):
        m=re.match(r'(\d+)([A-Z]+)$',d['nuc'])
        if not m: continue
        for l in d['levels'][:12]:
            if l['J'].strip('()')=='2+' and l['E']:
                e=l['E'];cc=None
                for g in l['g']:
                    if g['E'] and abs(g['E']-e)<max(3,.002*e):
                        try: cc=float(g['CC'])
                        except: cc=None
                AD[(int(m.group(1)),m.group(2).upper())]=(e,cc); break
M=rd('../work/be2_meas.tsv')
ST={'CE','CE^*','EE','GG','MuonicX-ray'}; TI={'DC','PB','TCS','Fast-Timing','TMC','Time-Delayed','RDM','RDDS','TRDM','RDM/ TDSA','TDSA/ RDM','TDSA','DSAM','DSA','RSM'}
G=defaultdict(lambda:{'S':[],'T':[]}); noa=set()
for r in M:
    k=(int(r['A']),r['El'].upper())
    if 'Su' in r['com'] or 'Un' in r['com']: continue
    if k not in AD: noa.add(k);continue
    E,cc=AD[k]
    if cc is None:
        Z=None
        if E>500: cc=0.0
        else: noa.add(k);continue
    K=40.81e13*E**-5.0/(1+cc)
    sd='S' if r['method'] in ST else 'T' if r['method'] in TI else None
    if not sd: continue
    # each paper's listed quantity -> ln tau(ps)
    if r['BE2'] and float(r['BE2'])>0 : v=float(r['BE2']);e=(float(r['BE2lo'])+float(r['BE2hi']))/2/v; lt=np.log(K/v)
    elif r['tau'] and float(r['tau'])>0: v=float(r['tau']);e=(float(r['tlo'])+float(r['thi']))/2/v; lt=np.log(v)
    else: continue
    if r['BE2'] and r['tau'] and sd=='T': v=float(r['tau']);e=(float(r['tlo'])+float(r['thi']))/2/v; lt=np.log(v)
    if e>0.6: continue
    G[k][sd].append((lt,(e*e+.02**2)**.5,r['method'],r['ref'],r['com']))
out=[]
for k,g in G.items():
    if not g['S'] or not g['T']: continue
    a=wmean([x[0] for x in g['S']],[x[1] for x in g['S']]);b=wmean([x[0] for x in g['T']],[x[1] for x in g['T']])
    d=a[0]-b[0];s=(a[1]**2+b[1]**2)**.5
    out.append(dict(nuc=f'{k[0]}{k[1]}',A=k[0],El=k[1],E=AD[k][0],cc=AD[k][1],nS=len(g['S']),nT=len(g['T']),lnS=a[0],sS=a[1],bS=a[2],lnT=b[0],sT=b[1],bT=b[2],d=d,sig=s,pull=d/s,half=half(f'{k[0]}{k[1]}'),g=g))
print('no alpha/E:',len(noa),'nuclei with one side at least',len(G))
s,S=summary('S vs T all',[x['d'] for x in out],[x['pull'] for x in out])
# individual measurement scatter
pickle.dump((out,dict(G),AD),open('../work/r2_out.pkl','wb'))
for x in sorted(out,key=lambda x:-abs(x['pull']))[:32]:
    print(x['nuc'],'E=%.1f'%x['E'],'nS',x['nS'],'nT',x['nT'],'tauS=%.4g(%.1f%%) tauT=%.4g(%.1f%%)'%(np.exp(x['lnS']),100*x['sS'],np.exp(x['lnT']),100*x['sT']),'d=%+.3f pull=%+.1f'%(x['d'],x['pull']))
# method pairs
ms=lambda m:{'CE':'CE','CE^*':'CEhi','EE':'EE','GG':'GG','MuonicX-ray':'EE'}.get(m) or ('DC' if m in('DC','PB','TCS','Fast-Timing','TMC','Time-Delayed') else 'RDM' if m in ('RDM','RDDS','TRDM','RSM') else 'DSA')
P=defaultdict(list)
for k,g in G.items():
    mm=defaultdict(list)
    for x in g['S']+g['T']: mm[ms(x[2])].append(x)
    w={m:wmean([y[0] for y in v],[y[1] for y in v]) for m,v in mm.items()}
    for a in w:
        for b in w:
            if a<b: P[(a,b)].append(((w[a][0]-w[b][0]),(w[a][0]-w[b][0])/(w[a][1]**2+w[b][1]**2)**.5,f'{k[0]}{k[1]}'))
for k,v in sorted(P.items()):
    if len(v)>=5: summary('ln tau '+k[0]+'-'+k[1],[y[0] for y in v],[y[1] for y in v]); w=np.array(v)[:,:2].astype(float); sg=w[:,0]/w[:,1]; print('      wmean %+.4f +- %.4f birge %.2f'%wmean(w[:,0],abs(sg)))
