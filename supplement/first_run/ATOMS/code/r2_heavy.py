import pickle,numpy as np
from common import *
out,G,AD=pickle.load(open('../work/r2_out.pkl','rb'))
print('nuclei with alpha>1'); 
for x in sorted(out,key=lambda x:x['A']):
    if x['cc'] and x['cc']>1: print(x['nuc'],'E=%.2f a=%.4g'%(x['E'],x['cc']),'nS',x['nS'],'nT',x['nT'],'d=%+.3f +- %.3f pull %+.1f'%(x['d'],x['sig'],x['pull']))
for lo,hi in((0,.05),(.05,1),(1,20),(20,3000)):
    q=[x for x in out if lo<=(x['cc'] or 0)<hi]
    if len(q)>2: print('alpha',lo,hi,len(q),'median %+.3f'%np.median([x['d'] for x in q]),'wmean %+.4f +- %.4f birge %.2f'%wmean([x['d'] for x in q],[x['sig'] for x in q]),sign_p([x['d'] for x in q]))
for n in('230TH','232TH','234U','236U','238U','238PU','240PU','242PU','244CM','246CM','248CM'):
    import re
    k=(int(n[:3]),n[3:]); 
    if k not in G: print(n,'-');continue
    E,cc=AD[k]
    print(n,'E',E,'cc',cc); 
    for s in 'ST':
        for l,e,m,r,c in G[k][s]: print('   ',s,m,r,c,'tau=%.4g ps (T1/2 %.4g) +-%.1f%%'%(np.exp(l),np.exp(l)*np.log(2),100*e))
