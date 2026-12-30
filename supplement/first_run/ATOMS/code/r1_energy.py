"""Do failing branching ratios come with shifted line energies (a different line under the same label)? + fate by third data set"""
import pickle,re,numpy as np
from collections import defaultdict,Counter
from scipy.stats import fisher_exact
exec(open('r1_build.py').read().split("rows=[];c=Counter()")[0])
from common import *
out=[x for x in pickle.load(open('../work/r1_out.pkl','rb')) if x['iso'] and x['derived']=='0']
P=np.array([x['pull'] for x in out]);D=np.array([x['d'] for x in out]);q=np.percentile(P,[16,84]);s=(q[1]-q[0])/2;S=1.4826*np.median(abs(D-np.median(D)))
E=defaultdict(list)
for nuc,L in by.items():
    for k,d in L:
        if k=='ADOPTED': continue
        for l in d['levels']:
            for g in l['g']:
                if g['E'] and g['dE']: E[(nuc,d['id'])].append((l['E'] or -9,g['E'],g['dE'],g['RI'],g['dRI']))
fn=lambda t: float(re.sub('[^0-9.]','',t))
def line(nuc,i,Elev,Eg):
    c=[(abs(e-Eg),e,de) for le,e,de,_,_ in E[(nuc,i)] if abs(le-Elev)<2 and abs(e-Eg)<1.6]
    return min(c)[1:] if c else None
tab=[[0,0],[0,0]]; fates=Counter(); rows=[]
for x in out:
    f=abs(x['pull'])/s>=4 and abs(x['d'])>=3*S; El=fn(x['Elev']); sh=0;n=0
    for t in('Eref','Eg'):
        a=line(x['nuc'],x['idA'],El,fn(x[t]));b=line(x['nuc'],x['idB'],El,fn(x[t]))
        if a and b: n+=1; z=abs(a[0]-b[0])/(a[1]**2+b[1]**2+.02**2)**.5; sh=max(sh,z)
    if not n: continue
    tab[int(f)][int(sh>3)]+=1
    if f: x['shift']=sh; rows.append(x)
print('rows: not failed / failed ; columns: energies agree / one line shifted by >3 sigma',tab,'odds',fisher_exact(tab))
# third data set decides (including in-beam sets)
allx=pickle.load(open('../work/r1_out.pkl','rb')); T=defaultdict(dict)
for x in allx:
    for a,ra,da,rb,db in(('idA','RArefv','dRAref','RAg','dRAg'),('idB','RBref','dRBref','RBg','dRBg')):
        T[(x['nuc'],x['Elev'],x['Eref'],x['Eg'])][x[a]]=(np.log(float(x[rb])/float(x[ra])),((float(x[db])/float(x[rb]))**2+(float(x[da])/float(x[ra]))**2+.0008)**.5)
lev=defaultdict(list)
for x in rows: lev[(x['nuc'],x['Elev'])].append(x)
o=open('../work/r1_fates.tsv','w'); o.write('nuc\tElev\tJ\tEref\tEg\tsetA\tratioA\tsetB\tratioB\tfactor\tpull\tshift_sigma\tthird\tfate\n')
C=Counter()
for k,v in lev.items():
    x=max(v,key=lambda x:abs(x['pull'])); t=T[(x['nuc'],x['Elev'],x['Eref'],x['Eg'])]; a,b=t[x['idA']],t[x['idB']]; votes=[]
    for i,(r,e) in t.items():
        if i in(x['idA'],x['idB']) : continue
        za,zb=abs(r-a[0])/(e**2+a[1]**2)**.5,abs(r-b[0])/(e**2+b[1]**2)**.5
        if za<2 and zb>3: votes.append(('A',i,np.exp(r)))
        elif zb<2 and za>3: votes.append(('B',i,np.exp(r)))
    va,vb=sum(z[0]=='A' for z in votes),sum(z[0]=='B' for z in votes); w=x['clsB'] if va>vb else x['clsA'] if vb>va else None
    fate='different line (energy shifted)' if x['shift']>3 else ('wrong side: '+w if w else 'two sets only or split vote'); C[fate]+=1
    o.write('\t'.join(map(str,[x['nuc'],x['Elev'],x['J'],x['Eref'],x['Eg'],x['idA'],'%.4g'%np.exp(a[0]),x['idB'],'%.4g'%np.exp(b[0]),'%.3g'%np.exp(abs(x['d'])),'%.1f'%x['pull'],'%.1f'%x['shift'],'; '.join(f'{z[1][:25]}={z[2]:.3g}->{z[0]}' for z in votes),fate]))+'\n')
print('failing levels',len(lev)); print(C.most_common())
