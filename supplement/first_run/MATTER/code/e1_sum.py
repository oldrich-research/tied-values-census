import sys; sys.path.insert(0,'code')
from lib import *
rows=[r for r in pickle.load(open('data/e1_rows.pkl','rb')) if np.isfinite(r['delta']) and r['rms']<2e-3 and r['ekT']/r['kTstat']<0.1]
IL=lambda r: '.' in '' 
def objs(rows,h=None,Tnear=298.15):
    by=collections.defaultdict(list)
    for r in rows:
        if h is None or half(r['key'])==h: by[r['key']].append(r)
    out=[]
    for k,rs in by.items():
        # per density paper: temps nearest 298, median over sound papers
        dp=collections.defaultdict(list)
        for r in rs: dp[(r['doi_r'],r['meth_r'])].append(r)
        per=[]
        for q,x in dp.items():
            t0=min((abs(r['T']-Tnear),r['T']) for r in x)[1]
            y=[r for r in x if abs(r['T']-t0)<0.6]
            sig=np.median([np.hypot(r['ekT']/r['kTstat'],r['ekb']/r['kTsound']) for r in y])
            per.append((np.median([r['delta'] for r in y]),sig,t0,q,y[0]['auth_r'],len(y),np.median([r['logeta'] for r in y]),y[0]['pspan'],y[0]['npt'],x))
        dl=[p[0] for p in per]
        r=rs[0]
        out.append(dict(key=k,name=r['name'],formula=r['formula'],M=r['M'],delta=np.median(dl),sig=np.median([p[1] for p in per]),nd=len(per),nw=len(set(z['doi_w'] for z in rs)),spread=(np.ptp(dl) if len(dl)>1 else np.nan),logeta=np.median([p[6] for p in per]),T=per[0][2],kT=np.median([z['kTsound'] for z in rs]),per=per))
    return out
if __name__=='__main__':
    h=sys.argv[1] if len(sys.argv)>1 else 'A'
    o=objs(rows,h); o.sort(key=lambda x:x['delta'])
    d=np.array([x['delta'] for x in o]); print('half',h,'n',len(o),'median %.4f'%np.median(d),'MAD-sigma %.4f'%mad(d))
    for x in o: print('%-38s d=%+.4f sig=%.4f nd=%d nw=%2d sprd=%.3f logeta=%.2f T=%.0f M=%.0f'%(x['name'][:38],x['delta'],x['sig'],x['nd'],x['nw'],x['spread'],x['logeta'],x['T'],x['M']))
