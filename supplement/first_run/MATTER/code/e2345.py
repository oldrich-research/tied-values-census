import sys; sys.path.insert(0,'code')
from lib import *
import vp
fits=pickle.load(open('data/vp_fits.pkl','rb'))
CAL=('Static calorimetry','Calvet microcalorimetry','DSC','drop calorimetry','drop microcalorimetry','Drop calorimetry','drop','calorimet')
def calor():
    """key-> list(kind,H kJ,u(1s),T,src,method)"""
    out=collections.defaultdict(list)
    for d in datasets('Molar enthalpy of vaporization or sublimation, kJ/mol',1):
        m=d['method'] or ''
        if not any(c.lower() in m.lower() for c in ('calorim','DSC')): continue
        kind='l' if 'iquid' in d['pphase'] else 's'
        for dd,v,u in d['pts']:
            kt=key(dd,'Temperature, K'); T=dd[kt] if kt else 298.15
            out[d['key']].append((kind,v,(u or 0.02*v)/2,T,d['doi'],m,d['pphase'],d['name']))
    D=pickle.load(open('data/wb.pkl','rb'))
    for k,o in D.items():
        for kind,tag in (('l','vap'),('s','sub')):
            for x in o[tag]:
                if x['meth']=='C' and x['H'] and x['T']: out[k].append((kind,x['H'],x['u'] or 0.004*x['H']+0.05,float(x['T']),'WB:'+x['ref'],'C(WebBook)','',o['name']))
            for x in o['pt'].get('ΔvapH°' if kind=='l' else 'ΔsubH°',[]):
                if x[3]=='C' and x[0]: out[k].append((kind,x[0],x[1] or 0.004*x[0]+0.05,298.15,'WB:'+x[4],'C(WebBook 298)','',o['name']))
    return out
def main():
    C=calor(); rows=[]
    for f in fits:
        for (kind,H,u,T,src,m,ph,nm) in C.get(f['key'],[]):
            if kind!=f['kind']: continue
            if src==f['doi'] and 'calor' not in m and 'DSC' not in m: continue
            shift=f['dCp']*(f['Tm']-T); Hc=H*1000+shift; e=np.sqrt((u*1000)**2+(0.2*shift)**2+f['eH']**2)
            rows.append(dict(kind=kind,key=f['key'],name=f['name'],formula=f['formula'],doi_p=f['doi'],meth_p=f['meth'],auth_p=f['auth'],Tm=f['Tm'],Hcc=f['H'],eH=f['eH'],Hcal=Hc,Tcal=T,shift=shift,src=src,mcal=m,u=u,delta=np.log(Hc/f['H']) if f['H']>0 else np.nan,sig=e/f['H'],dz=f['dz'],span=f['span'],pm=f['pm'],n=f['n'],M=f['M'],phase=ph,phase_p=f['phase'],rms=f['rms']))
    pickle.dump(rows,open('data/e23_rows.pkl','wb'))
    for kind in 'ls': print(kind,'pairs',sum(r['kind']==kind for r in rows),'objects',len({r['key'] for r in rows if r['kind']==kind}),'objects A',len({r['key'] for r in rows if r['kind']==kind and half(r['key'])=='A'}))
if __name__=='__main__': main()
