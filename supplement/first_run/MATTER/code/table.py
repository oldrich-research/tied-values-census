"""Summary table of all relations: objects, median, honest scatter, shares beyond 2,3,5 stated sigma, failures by the frozen bar."""
import sys; sys.path.insert(0,'code')
from lib import *
import e1_sum,e23_sum,e6_sum
OUT=[]
def add(rel,name,recs,unit):
    """recs: (label, delta, sigma_stated)"""
    recs=[r for r in recs if np.isfinite(r[1])]
    slips=[r for r in recs if abs(r[1])>2 and rel in('E1','E1m','E2','E3','E8')] ; rr=[r for r in recs if r not in slips]
    d=np.array([r[1] for r in rr]); s=np.array([max(r[2],1e-9) for r in rr]); m=np.median(d); sh=mad(d)
    f=[r for r in rr if abs(r[1])>=4*np.hypot(r[2],sh) and abs(r[1])>=3*sh]
    OUT.append((rel,name,len(recs),m,1.25*sh/np.sqrt(len(d)),sh,np.mean(abs(d)>2*s),np.mean(abs(d)>3*s),np.mean(abs(d)>5*s),len(f),len(slips),unit)); return f,slips
def main():
    F={}
    o=e1_sum.objs(e1_sum.rows); F['E1']=add('E1','sound vs static compressibility, pure liquids',[(x['name'],x['delta'],x['sig']) for x in o],'ln')
    rows=[r for r in pickle.load(open('data/e1m_rows.pkl','rb')) if r['ekT']<0.05]; by=collections.defaultdict(list)
    for r in rows: by[r['key']].append(r)
    F['E1m']=add('E1m','same, binary mixtures',[(v[0]['name'],np.median([x['delta'] for x in v]),np.hypot(np.median([x['ekT'] for x in v]),0.006)) for v in by.values()],'ln')
    for k,rel,n in (('l','E2','Clausius-Clapeyron, evaporation'),('s','E3','Clausius-Clapeyron, sublimation')):
        F[rel]=add(rel,n,[(x['name'],x['delta'],x['sig']) for x in e23_sum.objs(e23_sum.rows,k)],'ln')
    R=pickle.load(open('data/e45_rows.pkl','rb')); by=collections.defaultdict(list)
    for r in R: by[r['key']].append(r)
    F['E4']=add('E4','p(solid)=p(liquid) at melting',[(v[0]['name'],np.median([x['dln'] for x in v]),np.median([x['e'] for x in v])) for v in by.values()],'ln p')
    F['E5']=add('E5','DsubH-DvapH=DfusH at melting, kJ/mol',[(v[0]['name'],np.median([(x['dH']-x['Hf'])/1e3 for x in v]),np.median([np.hypot(x['edH'],x['uHf']) for x in v])/1e3) for v in by.values() if np.isfinite(v[0]['Hf'])],'kJ/mol')
    for f,l in (('data/e6_rows.pkl','E6'),('data/e6v2_rows.pkl','E6v2')):
        F[l]=add(l,'freezing point limit vs DfusH'+(' (free curvature)' if 'v2' in l else ''),[(x['name'],x['delta'],x['sig']) for x in e6_sum.objs(pickle.load(open(f,'rb')))],'ln')
    R=pickle.load(open('data/e7_rows.pkl','rb')); by=collections.defaultdict(list)
    for r in R: by[(r['key'],r['doi_c'])].append(r)
    rec=[]
    for k,v in by.items():
        bt=collections.defaultdict(list)
        for r in v: bt[r['T']].append(r)
        rec.append((v[0]['name']+' / '+v[0]['auth_c'],np.median([q[0]['slope']-np.median([z['forced'] for z in q]) for q in bt.values()]),np.median([np.hypot(r['eslope'],r['eforced']) for r in v])))
    F['E7']=add('E7','dcp/dp vs density, per 100 MPa (liquid x laboratory)',rec,'rel./100 MPa')
    R=pickle.load(open('data/e8_rows.pkl','rb')); by=collections.defaultdict(list)
    for r in R: by[r['key']].append(r)
    F['E8']=add('E8','conductivity/(rho cp)=diffusivity',[(v[0]['name'],np.median([x['delta'] for x in v]),np.median([x['sig'] for x in v])) for v in by.values()],'ln')
    R=pickle.load(open('data/e9_rows.pkl','rb')); by=collections.defaultdict(list)
    for r in R:
        by[r['key']].append(r)
    F['E9']=add('E9','cpE vs dHE/dT at x=0.5, J/K/mol',[(v[0]['name'],np.median([x['cpE']-x['dHdT'] for x in v]),np.median([np.hypot(x['e1'],x['e2']) for x in v])) for v in by.values()],'J/K/mol')
    print('%-5s %-55s %4s %9s %8s %8s %5s %5s %5s %4s %4s'%('rel','name','n','median','se','scatter','>2s','>3s','>5s','fail','slip'))
    with open('data/table_relations.tsv','w') as g:
        g.write('relation\tname\tobjects\tmedian\tse_median\thonest_scatter_1sigma\tshare_gt2\tshare_gt3\tshare_gt5\tfailures\tdatabank_slips\tunit\n')
        for r in OUT:
            print('%-5s %-55s %4d %+9.4f %8.4f %8.4f %5.2f %5.2f %5.2f %4d %4d %s'%r); g.write('\t'.join(str(x) if not isinstance(x,float) else '%.5g'%x for x in r)+'\n')
    for k,(f,s) in F.items(): print(k,'FAIL',[(a[:40],round(b,3),round(c,3)) for a,b,c in f],'SLIP',[(a[:40],round(b,2)) for a,b,c in s])
    return F
if __name__=='__main__': main()
