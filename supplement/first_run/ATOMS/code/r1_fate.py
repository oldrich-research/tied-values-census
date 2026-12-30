"""Fate of R1 failures: neighbour lines, weakness, third data sets."""
import pickle,re,numpy as np
from collections import defaultdict,Counter
from common import *
ds=pickle.load(open('../work/ensdf.pkl','rb')); idx=defaultdict(list)
for d in ds: idx[(d['nuc'],d['id'])].append(d)
out=[x for x in pickle.load(open('../work/r1_out.pkl','rb')) if x['iso'] and x['derived']=='0']
P=np.array([x['pull'] for x in out]);D=np.array([x['d'] for x in out]);q=np.percentile(P,[16,84]);s=(q[1]-q[0])/2;S=1.4826*np.median(abs(D-np.median(D)))
lines={}
def LN(nuc,id_):
    k=(nuc,id_)
    if k not in lines:
        a=[]
        for d in idx[k]:
            for l in d['levels']:
                for g in l['g']:
                    if g['E']: a.append((g['E'],g['RI'] or 0))
            for g in d['free']:
                if g['E']: a.append((g['E'],g['RI'] or 0))
        lines[k]=np.array(sorted(a)) if a else np.zeros((0,2))
    return lines[k]
def nb(nuc,id_,E,w=2.5):
    a=LN(nuc,id_); return int((abs(a[:,0]-E)<w).sum()) if len(a) else 0
fn=lambda t: float(re.sub('[^0-9.]','',t))
res=[]
for x in out:
    Eg,Er=fn(x['Eg']),fn(x['Eref'])
    # which line is stronger where; weak line relative intensity in set
    n=max(nb(x['nuc'],x['idA'],Eg)-1,nb(x['nuc'],x['idB'],Eg)-1,nb(x['nuc'],x['idA'],Er)-1,nb(x['nuc'],x['idB'],Er)-1)
    ma=LN(x['nuc'],x['idA'])[:,1].max(); mb=LN(x['nuc'],x['idB'])[:,1].max()
    w=min(float(x['RAg'])/ma,float(x['RARefv'] if 'RARefv' in x else x['RArefv'])/ma,float(x['RBg'])/mb,float(x['RBref'])/mb)
    f=abs(x['pull'])/s>=4 and abs(x['d'])>=3*S
    res.append((f,n>0,w,x))
f=np.array([r[0] for r in res]);n=np.array([r[1] for r in res]);w=np.array([r[2] for r in res])
print('s,S',s,S,'neighbour line within 2.5 keV: failures %.2f, others %.2f'%(n[f].mean(),n[~f].mean()))
for lo,hi in((0,1e-4),(1e-4,1e-3),(1e-3,1e-2),(1e-2,.1),(.1,1.1)): m=(w>=lo)&(w<hi); print('weakest line',lo,hi,m.sum(),'fail share %.3f'%f[m].mean(),'with neighbour',round(f[m&n].mean(),3),'without',round(f[m&~n].mean(),3))
c=[r for r in res if r[0] and not r[1]]; c.sort(key=lambda r:-r[2]); print(len(c),'failures without neighbour')
for _,_,ww,x in c[:32]: print('w=%.3g'%ww,x['nuc'],x['Elev'],x['J'],'ref',x['Eref'],'g',x['Eg'],'|',x['idA'][:28],x['RArefv'],x['RAg'],'|',x['idB'][:28],x['RBref'],x['RBg'],'r=%.2f p=%.1f'%(np.exp(x['d']),x['pull']))
