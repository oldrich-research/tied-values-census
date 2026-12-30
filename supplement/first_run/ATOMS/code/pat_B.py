from common import *
import pickle,re
from collections import defaultdict
from scipy.stats import binomtest
B1=lambda x,alt: (int((np.array(x)>0).sum()),len(x),binomtest(int((np.array(x)>0).sum()),len(x),alternative=alt).pvalue)
o=[x for x in pickle.load(open('../work/r7_out.pkl','rb')) if x['half']=='B']
u=defaultdict(list)
for x in o:
    if x['cls'] in('β−','β+') and x['d']!=0: u[(x['cls'],x['item'])].append(x)
for c in('β−','β+',None):
    m=[np.median([y['d'] for y in v]) for k,v in u.items() if c is None or k[0]==c]; print('P1',c or 'both','items',len(m),'median %+.2f keV'%np.median(m),B1([z for z in m if z!=0],'less'))
b=[x for x in o if x['cls'] in('β−','β+') and x['yr']]
for lo,hi in((1930,1970),(1970,1980),(1980,1996),(1996,2021)): q=[x['pull'] for x in b if lo<=x['yr']<hi]; print('   pull',lo,hi,len(q),'%.2f'%np.median(q),sign_p(q))
R=[x for x in pickle.load(open('../work/r1_out.pkl','rb')) if x['half']=='B' and x['iso'] and x['derived']=='0' and (x['clsA']=='NG')!=(x['clsB']=='NG')]
lv=defaultdict(list)
for x in R:
    d=x['d'] if x['clsB']=='NG' else -x['d']; I=.5*(np.log(float(x['RAg'])/float(x['RArefv']))+np.log(float(x['RBg'])/float(x['RBref'])))
    if I<-2: lv[(x['nuc'],x['Elev'])].append(d)
m=[np.median(v) for v in lv.values()]; print('P3 levels',len(m),'median %+.3f'%np.median(m),B1(m,'less'))
E,T,Z=pickle.load(open('../work/r4_out.pkl','rb'))
for nm,f in(('rare earths',lambda z:57<=z<=71),('others',lambda z:not 57<=z<=71)):
    q=defaultdict(list)
    for x in E:
        if x['half']=='B' and x['c']=='edge' and x['pair'] in('L1-L3','L1-L2') and f(x['Z']): q[x['el']].append(x['d'])
    m=[np.mean(v) for v in q.values()]; print('P4',nm,'elements',len(m),'median %+.2f eV'%np.median(m),B1(m,'greater'),{k:round(float(np.mean(v)),1) for k,v in q.items()})
