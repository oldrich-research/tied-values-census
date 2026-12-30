"""R5: limiting slope of the freezing line of a pure crystal i against its calorimetric heat of fusion."""
from lib import *
HF=collections.defaultdict(list); TM=collections.defaultdict(list); TR=collections.defaultdict(list)
for r in recs("ncomp=1 and prop like 'Molar enthalpy of transition or fusion%'"):
    ph=[x.split('#')[0] for x in r.phases]; k=r.keys[0]
    for d in table(r):
        if any('Liquid'==x for x in ph) and any('rystal' in x and 'liquid' not in x for x in ph):
            if d['y'] and d['y']>0: HF[k].append((r.doi,d['y'],(d['u'] or .06*d['y'])/2,r.method,d['T'],ph))
        elif sum('rystal' in x and 'liquid' not in x for x in ph)>=2: TR[k].append((r.doi,d['y'],d['T'],ph))
for r in recs("ncomp=1 and prop in ('Normal melting temperature, K','Triple point temperature, K')"):
    ph=[x.split('#')[0] for x in r.phases]
    for d in table(r):
        if any('Liquid'==x for x in ph) and any('rystal' in x and 'liquid' not in x for x in ph): TM[r.keys[0]].append((r.doi,d['y'],ph))
        elif sum('rystal' in x and 'liquid' not in x for x in ph)>=2: TR[r.keys[0]].append((r.doi,None,d['y'],ph))
def frac(comp,i,M):
    """mole fraction of component i in a binary from one composition entry"""
    for l,c,ph,x in comp:
        if c is None or c>1: continue
        o=1-c; Mc,Mo=M[c],M[o]
        if l=='Mole fraction': xc=x
        elif l=='Mass fraction' and Mc and Mo: xc=(x/Mc)/(x/Mc+(1-x)/Mo) if 0<=x<=1 else None
        elif l.startswith('Molality') and Mo: xc=x/(x+1000/Mo)
        elif l.startswith('Mass ratio of solute') and Mc and Mo: xc=(x/Mc)/(x/Mc+1/Mo)
        elif l.startswith('Amount ratio of solute'): xc=x/(1+x)
        else: continue
        if xc is None: continue
        return xc if c==i else 1-xc
    return None
S=collections.defaultdict(list); INFO={}
for r in recs("ncomp=2 and prop='Solid-liquid equilibrium temperature, K' and phases like '%rystal%#%'"):
    ph=[p for p in r.phases if 'rystal' in p and '#' in p and 'intercomp' not in p and 'liquid' not in p]
    if len(ph)!=1 or r.pres[0]!='Direct value, X': continue
    i=int(ph[0].split('#')[1]) if ph[0].split('#')[1] in '01' else None
    if i is None: continue
    M=[molmass(CMP[k][1]) for k in r.keys]
    for d in table(r):
        x=frac(d['comp'],i,M)
        if x is not None and (d['p'] is None or d['p']<=1000) and d['y']>50: S[(r.keys[i],r.keys[1-i],r.doi)].append((x,d['y'],(d['u'] or 1.)/2)); INFO[(r.keys[i],r.keys[1-i],r.doi)]=(r.method,ph[0].split('#')[0],r.year)
for r in recs("ncomp=2 and prop in ('Mole fraction','Mass fraction','Molality, mol/kg','Mass ratio of solute to solvent') and phases like '%rystal%#%' and phase like 'Liquid%'"):
    ph=[p for p in r.phases if 'rystal' in p and '#' in p and 'intercomp' not in p and 'liquid' not in p]
    if len(ph)!=1 or len(r.phases)!=2: continue
    i=int(ph[0].split('#')[1]) if ph[0].split('#')[1] in '01' else None; c=r.pres[3]
    if i is None or c not in (0,1): continue
    M=[molmass(CMP[k][1]) for k in r.keys]
    for d in table(r):
        x=frac([(r.prop.split(',')[0],c,'',d['y'])],i,M)
        if x is not None and d['T'] and (d['p'] is None or d['p']<=1000): S[(r.keys[i],r.keys[1-i],r.doi)].append((x,d['T'],.25)); INFO.setdefault((r.keys[i],r.keys[1-i],r.doi),(r.method,ph[0].split('#')[0],r.year))
def med(v): return float(np.median(v))
def hfus(k):
    by=collections.defaultdict(list)
    for doi,h,u,m,T,ph in HF.get(k,[]): by[doi].append((h,u))
    v=[med([a for a,b in x]) for x in by.values()]; o=[med([b for a,b in x]) for x in by.values()]
    if not v: return None
    return med(v),float(np.hypot(max(med(o),.02*med(v))/len(v)**.5,np.ptp(v)/2/len(v)**.5 if len(v)>1 else 0)),len(v),sorted(zip(by,v))
def fit(x,T,Tm,deg,off):
    tau=1/T-1/Tm; cols=[tau]+[(1-x)**j for j in range(2,2+deg)]
    if off: cols.append(np.ones_like(x))
    A=np.array(cols).T; y=np.log(x)
    c,_,rk,_=np.linalg.lstsq(A,y,rcond=None)
    if rk<A.shape[1]: return None
    dof=len(x)-A.shape[1]; rr=y-A@c
    s2=max(float(rr@rr)/max(dof,1),(c[0]/T.mean()**2*.15)**2)
    cov=np.linalg.inv(A.T@A)*s2
    return -c[0]*R/1000,float(np.sqrt(cov[0,0]))*R/1000,c,float(np.sqrt(rr@rr/len(x)))
def one(key,xmin=.7):
    i,j,doi=key; h=hfus(i)
    if not h: return None
    a=np.array(S[key]); pure=a[a[:,0]>=.99999]
    if len(pure): Tm=med(pure[:,1]); src='same'
    else:
        t=[y for d,y,ph in TM.get(i,[]) if d==doi]
        if t: Tm=med(t); src='paper'
        elif TM.get(i): Tm=med([y for d,y,ph in TM[i]]); src='other'
        else: return None
    a=a[(a[:,0]>=xmin)&(a[:,0]<.9995)&(a[:,1]<Tm+1)]
    # stay above any listed solid-solid transition
    tr=[t for d,hh,t,ph in TR.get(i,[]) if t and t<Tm-1]; ttr=max(tr) if tr else None
    if ttr: a=a[a[:,1]>ttr-.5]
    if len(a)<4 or len(set(np.round(a[:,0],4)))<4 or 1-a[:,0].min()<.08: return None
    off=(src=='other')
    f1=fit(a[:,0],a[:,1],Tm,1,off); f2=fit(a[:,0],a[:,1],Tm,2,off) if len(a)>=6+off else None
    if not f1 or f1[0]<=0: return None
    H,s=f1[0],f1[1]
    if f2 and f2[0]>0: s=np.hypot(s,abs(f2[0]-H)/2)
    # error of Tm (0.3 K) carried into the slope
    g=fit(a[:,0],a[:,1],Tm+.3,1,off); s=np.hypot(s,abs(g[0]-H))
    return dict(H=H,s=float(s),A=float(f1[2][1]),rms=f1[3],n=len(a),xmin=float(a[:,0].min()),Tm=Tm,src=src,h=h,ttr=ttr,xmax=float(a[:,0].max()))
def main():
    rows=[]
    for key in sorted(S):
        o=one(key)
        if not o: continue
        i,j,doi=key; h=o['h']; sd=float(np.hypot(o['s']/o['H'],h[1]/h[0]))
        rows.append([i,CMP[i][0],CMP[j][0],half(i),doi,INFO[key][2],INFO[key][0],INFO[key][1],'ion' if is_ionic(i) else 'mol','ion' if is_ionic(j) else 'mol',o['Tm'],o['src'],o['ttr'],o['n'],o['xmin'],o['xmax'],o['H'],o['s'],h[0],h[1],h[2],o['A'],float(np.log(o['H']/h[0])),sd,h[0]*1000/o['Tm']/R,j])
    cols='key_i crystal partner half doi year method phase class_i class_j Tm Tm_src T_transition n xmin xmax H_eff s_H H_fus s_Hfus n_Hfus A d s dS_fus_over_R key_j'.split()
    tsv('R5_liquidus.tsv',cols,rows,'H in kJ/mol; d=ln(H_eff/H_fus) from the limiting liquidus slope'); return rows
if __name__=='__main__':
    rows=main(); print(len(S),'series with a named pure crystal;',len(rows),'usable'); d=np.array([r[22] for r in rows]); s=np.array([r[23] for r in rows])
    summary(d,s,'R5 all'); g=s<.12
    for a in ('mol','ion'):
        for b in ('mol','ion'):
            m=np.array([r[8]==a and r[9]==b for r in rows])
            if m.sum()>3: summary(d[m],s[m],f'  i {a} partner {b}'); 
            if (m&g).sum()>3: summary(d[m&g],s[m&g],f'  i {a} partner {b} s<.12')
