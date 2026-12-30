from common import *
from collections import defaultdict
R=rd('../work/r1_pairs.tsv'); out=[]
F=0.02
for r in R:
    v=[float(r[k]) for k in('RArefv','dRAref','RAg','dRAg','RBref','dRBref','RBg','dRBg')]
    d=np.log(v[2]/v[0])-np.log(v[6]/v[4])
    s2=sum((v[i+1]/v[i])**2+F*F for i in(0,2,4,6))
    s=s2**.5
    if max(v[i+1]/v[i] for i in(0,2,4,6))>0.5: continue
    iso=r['clsA'] not in('BEAM','NGR') and r['clsB'] not in('BEAM','NGR')
    out.append(dict(r,d=d,sig=s,pull=d/s,iso=iso,half=half(r['nuc'])))
def cl(o,f): return [x for x in o if f(x)]
iso=cl(out,lambda x:x['iso'] and x['derived']=='0'); isod=cl(out,lambda x:x['iso'] and x['derived']=='1')
mix=cl(out,lambda x:not x['iso'] and x['derived']=='0')
for n,o in(('ISO clean',iso),('ISO derived-note',isod),('BEAM/NGR vs any',mix)): 
    s,S=summary(n,[x['d'] for x in o],[x['pull'] for x in o])
    if n=='ISO clean': sI,SI=s,S
    print('   near-zero |pull|<0.05:',sum(abs(x['pull'])<.05 for x in o)/len(o),'exact',sum(abs(x['d'])<1e-9 for x in o))
c=defaultdict(list)
for x in iso: c[tuple(sorted((x['clsA'],x['clsB'])))].append(x)
for k,o in sorted(c.items()): summary(str(k),[x['d'] for x in o],[x['pull'] for x in o])
fail=sorted([x for x in iso if abs(x['pull'])/sI>=4 and abs(x['d'])>=3*SI],key=lambda x:-abs(x['pull']))
print('failures',len(fail),'levels',len({(x['nuc'],x['Elev']) for x in fail}))
with open('../work/r1_fail.tsv','w') as f:
    H=list(fail[0]); f.write('\t'.join(H)+'\n'); [f.write('\t'.join(str(x[h]) for h in H)+'\n') for x in fail]
import pickle; pickle.dump(out,open('../work/r1_out.pkl','wb'))
for x in fail[:60]: print(x['nuc'],x['Elev'],x['J'],'ref',x['Eref'],'g',x['Eg'],'|',x['clsA'],x['idA'][:26],x['RArefv'],x['RAg'],x['dRAg'],'|',x['clsB'],x['idB'][:26],x['RBref'],x['RBg'],x['dRBg'],'| r=%.2f pull=%.1f'%(np.exp(x['d']),x['pull']))
