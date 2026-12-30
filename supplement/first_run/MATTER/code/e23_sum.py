import sys; sys.path.insert(0,'code')
from lib import *
rows=pickle.load(open('data/e23_rows.pkl','rb'))
def objs(rows,kind,h=None):
    by=collections.defaultdict(list)
    for r in rows:
        if r['kind']==kind and np.isfinite(r['delta']) and (h is None or half(r['key'])==h) and r['eH']/r['Hcc']<0.1 and abs(r['shift'])<0.25*r['Hcal']: by[r['key']].append(r)
    out=[]
    for k,rs in by.items():
        pp=collections.defaultdict(list)
        for r in rs: pp[r['doi_p']+r['meth_p']].append(r)
        dl=[np.median([x['delta'] for x in v]) for v in pp.values()]
        r=rs[0]
        out.append(dict(key=k,name=r['name'],formula=r['formula'],M=r['M'],delta=np.median(dl),sig=np.median([x['sig'] for x in rs]),np=len(pp),nc=len({x['src'] for x in rs}),spread=np.ptp(dl),cals=np.ptp([x['Hcal']/x['Hcc'] for x in rs if x['doi_p']==rs[0]['doi_p']]),Hcc=np.median([x['Hcc'] for x in rs]),Tm=np.median([x['Tm'] for x in rs]),shift=np.median([x['shift'] for x in rs]),pm=np.median([x['pm'] for x in rs]),meth=Counter_top([x['meth_p'] for x in rs]),mc=Counter_top([x['mcal'] for x in rs]),dz=np.median([x['dz'] for x in rs])))
    return out
def Counter_top(x): return collections.Counter(x).most_common(1)[0][0]
if __name__=='__main__':
    h=sys.argv[1]
    for kind in 'ls':
        o=objs(rows,kind,h); o.sort(key=lambda x:x['delta']); d=np.array([x['delta'] for x in o])
        print('=== kind',kind,'n',len(o),'median %.4f MADs %.4f'%(np.median(d),mad(d)))
        for x in o: print('%-34s %+.3f sig=%.3f np=%d nc=%d spr=%.3f H=%.1f Tm=%.0f shift=%.1f p=%.2gPa dz=%.3f %s | %s'%(x['name'][:34],x['delta'],x['sig'],x['np'],x['nc'],x['spread'],x['Hcc']/1e3,x['Tm'],x['shift']/1e3,x['pm'],x['dz'],x['meth'][:22],x['mc'][:20]))
