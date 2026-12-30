import sys; sys.path.insert(0,'code')
from lib import *
def objs(rows,h=None):
    by=collections.defaultdict(list)
    for r in rows:
        if np.isfinite(r['delta']) and r['eHc']/r['Hc']<0.12 and (h is None or half(r['key'])==h): by[r['key']].append(r)
    nm={}
    for d in con.execute('select keys,names from ds where nc=1'): nm.setdefault(d[0],d[1])
    out=[]
    for k,rs in by.items():
        d=[r['delta'] for r in rs]
        out.append(dict(key=k,name=nm.get(k) or rs[0]['sys'],delta=np.median(d),sig=np.median([r['sig'] for r in rs]),n=len(rs),npart=len({r['partner'] for r in rs}),spread=mad(d) if len(d)>2 else np.nan,H=rs[0]['H'],nH=rs[0]['nH'],hs=np.ptp([z[0] for z in rs[0]['hfs']])/rs[0]['H'],Hc=np.median([r['Hc'] for r in rs]),Tm=rs[0]['Tm'],dS=rs[0]['H']/rs[0]['Tm'],rs=rs,slope=np.median([r['slope']/r['Hc'] for r in rs])))
    return out
if __name__=='__main__':
    rows=pickle.load(open('data/e6v2_rows.pkl' if len(sys.argv)>2 else 'data/e6_rows.pkl','rb')); o=objs(rows,sys.argv[1]); o.sort(key=lambda x:x['delta']); d=np.array([x['delta'] for x in o])
    print('n',len(d),'median',np.median(d),'MADs',mad(d))
    for x in o: print('%-40s %+.3f sig=%.3f curves=%d partners=%d spr=%.2f Hcal=%.1f(n%d,%.2f) Hcryo=%.1f Tm=%.1f dS/R=%.1f slope=%.2f %s'%(x['name'][:40],x['delta'],x['sig'],x['n'],x['npart'],x['spread'],x['H']/1e3,x['nH'],x['hs'],x['Hc']/1e3,x['Tm'],x['dS']/R,x['slope'],'own' if x['rs'][0]['own'] else ''))
