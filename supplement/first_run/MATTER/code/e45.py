"""E4: p_s(Tm)=p_l(Tm); E5: DsubH(Tm)-DvapH(Tm)=DfusH(cal). Loop solid-liquid-gas."""
import sys; sys.path.insert(0,'code')
from lib import *
fits=pickle.load(open('data/vp_fits.pkl','rb'))
def fus():
    out=collections.defaultdict(list)
    for d in datasets('Molar enthalpy of transition or fusion, kJ/mol',1):
        m=d['method'] or ''
        if any(b in m.lower() for b in ('deriv','chromat','correl','calc','vapor')): continue
        ph=json.loads(d['phases'])
        if d['pphase'] in ('Liquid','Glass') or not d['pphase']: continue
        if 'rystal' not in d['pphase'] or not any((x or '').strip()=='Liquid' or 'Liquid'==(x or '') for x in ph): continue
        for dd,v,u in d['pts']:
            kt=key(dd,'Temperature, K'); 
            out[d['key']].append(dict(H=v*1e3,u=(u or 0.04*v)*500,T=dd[kt] if kt else -1.,phase=d['pphase'],to=d['refphase'],phs=json.loads(d['phases']),doi=d['doi'],meth=m))
    return out
def tms():
    out=collections.defaultdict(list)
    for prop in ('Normal melting temperature, K','Triple point temperature, K'):
        for d in datasets(prop,1):
            if d['pphase'] in ('Glass','Nematic liquid crystal'): continue
            ph=json.loads(d['phases'])
            if prop.startswith('Triple') and not any('iquid' in (x or '') for x in ph): continue
            for dd,v,u in d['pts']: out[d['key']].append((v,u,d['pphase'],d['doi']))
    return out
def main():
    F=fus(); TM=tms(); wb=pickle.load(open('data/wb.pkl','rb'))
    by=collections.defaultdict(lambda:dict(l=[],s=[]))
    for f in fits: by[f['key']][f['kind']].append(f)
    rows=[]
    for k,b in by.items():
        if not b['l'] or not b['s']: continue
        t=[x[0] for x in TM.get(k,[])]; 
        if k in wb:
            for q in ('Ttriple','Tfus'): t+=[x[0] for x in wb[k]['pt'].get(q,[]) if x[0]]
        if not t: 
            t=[x['T'] for x in F.get(k,[]) if x['T']>0]
        if not t: continue
        Tm=np.median(sorted(t)[-max(1,(len(t)+1)//2):])  # upper half median (highest-melting form)
        hf=[x for x in F.get(k,[]) if (x['T']==-1 or abs(x['T']-Tm)<4)]
        if k in wb and not hf: hf=[dict(H=x['H']*1e3,u=500.,T=x['T'],doi='WB:'+x['ref'],meth='WB') for x in wb[k]['fus'] if x['H'] and x['T'] and abs(x['T']-Tm)<4]
        def at(f):
            T0=f['Tm']; lp=f['lnp']-f['H']/(1+f['dz'])/R*(1/Tm-1/T0)+f['dCp']/R*(T0/Tm-1+np.log(Tm/T0))
            H=f['H']+f['dCp']*(Tm-T0)
            e=np.hypot(f['elnp'],np.hypot(f['eH'],0.2*abs(f['dCp']*(Tm-T0)))/R*abs(1/Tm-1/T0))
            return lp,e,H,np.hypot(f['eH'],0.2*abs(f['dCp']*(Tm-T0)))
        for s in b['s']:
            for l in b['l']:
                if s['Tmin']>Tm+3 or l['Tmax']<Tm-3: continue
                a=at(s); c=at(l)
                rows.append(dict(key=k,name=s['name'],formula=s['formula'],M=s['M'],Tm=Tm,nTm=len(t),dln=a[0]-c[0],e=np.hypot(np.hypot(a[1],c[1]),0.02),dH=a[2]-c[2],edH=np.hypot(a[3],c[3]),Hf=np.median([x['H'] for x in hf]) if hf else np.nan,uHf=np.median([x['u'] for x in hf]) if hf else np.nan,nHf=len(hf),doi_s=s['doi'],doi_l=l['doi'],ms=s['meth'],ml=l['meth'],as_=s['auth'],al=l['auth'],gap_s=Tm-s['Tm'],gap_l=l['Tm']-Tm,phase=s['phase'],Hs=a[2],Hl=c[2],T1=s['Tmax'],T2=l['Tmin'],hfd=[(x['H'],x['T'],x['doi']) for x in hf]))
    pickle.dump(rows,open('data/e45_rows.pkl','wb')); ks={r['key'] for r in rows}
    print('pairs',len(rows),'objects',len(ks),'with Hf',len({r['key'] for r in rows if np.isfinite(r['Hf'])}))
if __name__=='__main__': 
    if len(sys.argv)<2: main()
    rows=pickle.load(open('data/e45_rows.pkl','rb')); h='A' if len(sys.argv)<2 else sys.argv[1]
    by=collections.defaultdict(list)
    for r in rows:
        if half(r['key'])==h: by[r['key']].append(r)
    o=[]
    for k,rs in by.items():
        r=rs[0]; o.append((np.median([x['dln'] for x in rs]),np.median([x['e'] for x in rs]),r['name'],len(rs),np.median([(x['dH']-x['Hf'])/1e3 for x in rs]),np.median([x['edH']/1e3 for x in rs]),r['Hf']/1e3,r['Tm'],r['ms'][:12],r['ml'][:12],np.median([x['gap_s'] for x in rs]),np.median([x['gap_l'] for x in rs]),np.ptp([x['dln'] for x in rs])))
    o.sort(); d=np.array([x[0] for x in o]); print('E4 n',len(d),'median',np.median(d),'MADs',mad(d)); q=np.array([x[4] for x in o if np.isfinite(x[4])]); print('E5 n',len(q),'median kJ',np.median(q),'MADs',mad(q))
    for x in o: print('%+.3f e=%.3f %-36s n=%d  dHs-Hf=%+.1f(%.1f) Hf=%.1f Tm=%.1f %s|%s gaps %.0f %.0f spr=%.2f'%(x[0],x[1],x[2][:36],*x[3:]))
