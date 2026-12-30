"""R3: temperature slope of ln gamma_infinity against the calorimetric heat of solution (liquid solute) at infinite dilution."""
from lib import *
from r5_liquidus import TM,med,frac
G=collections.defaultdict(lambda: collections.defaultdict(list)); GM={}
for r in recs("ncomp=2 and prop='Activity coefficient'"):
    c=r.pres[3]
    if c not in (0,1): continue
    M=[molmass(CMP[k][1]) for k in r.keys]
    for d in table(r):
        x=frac(d['comp'],c,M)
        if x is None or x>1e-4 or not d['T'] or d['y']<=0: continue
        G[(r.keys[c],r.keys[1-c])][r.doi].append((d['T'],d['y'],(d['u'] or .06*d['y'])/2)); GM[(r.keys[c],r.keys[1-c],r.doi)]=r.method
HE=collections.defaultdict(lambda: collections.defaultdict(list))
for r in recs("ncomp=2 and prop like 'Excess molar enthalpy%'"):
    M=[molmass(CMP[k][1]) for k in r.keys]
    for d in table(r):
        x=frac(d['comp'],0,M)
        if x is None or not d['T'] or (d['p'] is not None and d['p']>2000): continue
        a,b=r.keys; HE[(a,b)][(r.doi,round(d['T'],0))].append((x,d['y'],(d['u'] or 0)/2)); HE[(b,a)][(r.doi,round(d['T'],0))].append((1-x,d['y'],(d['u'] or 0)/2))
SOL=collections.defaultdict(lambda: collections.defaultdict(list)); SM={}
for r in recs("ncomp=2 and prop like 'Molar enthalpy of solution%'"):
    M=[molmass(CMP[k][1]) for k in r.keys]; solv=json.loads(r.solvent) if r.solvent else []
    solid=('solid' in r.method.lower())
    for d in table(r):
        x0=frac(d['comp'],0,M)
        if x0 is None or not d['T'] or (d['p'] is not None and d['p']>2000): continue
        # solute = the dilute one
        c=0 if x0<.5 else 1; x=x0 if c==0 else 1-x0
        if solv and solv[0] in (0,1) and solv[0]==c: continue
        if x<=.02: SOL[(r.keys[c],r.keys[1-c])][(r.doi,round(d['T'],0))].append((x,d['y'],(d['u'] or 0)/2,solid,r.pres[1])); SM[(r.keys[c],r.keys[1-c],r.doi)]=r.method
def liquid_at(k,T):
    t=TM.get(k); return None if not t else med([y for d,y,ph in t])<T-1
def cal(key):
    """list of (H, s, T, source, doi)"""
    out=[]
    for (doi,T),v in SOL.get(key,{}).items():
        a=np.array([x[:3] for x in v],float); 
        if v[0][3]: continue
        w=a[a[:,0]<=max(.005,a[:,0].min()*1.5)] if len(a)>3 else a
        out.append((float(np.median(w[:,1])),float(max(np.median(w[:,2]),np.std(w[:,1])/len(w)**.5,.02*abs(np.median(w[:,1])))),T,'sol',doi))
    for (doi,T),v in HE.get(key,{}).items():
        a=np.array(sorted(v)); a=a[(a[:,0]>0)&(a[:,0]<1)]
        if len(a)<6 or a[:,0].min()>.1: continue
        # limit of HE/(x(1-x)) for x->0: Redlich-Kister with 3 and 4 terms
        z=a[:,1]/(a[:,0]*(1-a[:,0])); w=a[:,0]*(1-a[:,0]); lim=[]
        for n in (3,4,5):
            if len(a)<n+2: continue
            A=np.vander(2*a[:,0]-1,n,increasing=True)*w[:,None]; c,_,_,_=np.linalg.lstsq(A,a[:,1],rcond=None); lim.append(float(np.vander([-1.],n,increasing=True)[0]@c))
        if len(lim)<2: continue
        out.append((lim[1],float(max(np.ptp(lim)/2,.03*abs(lim[1]))),T,'HE',doi))
    return out
def main():
    rows=[]
    for key in sorted(G):
        c=cal(key)
        if not c: continue
        i,j=key; g=[]
        for doi,v in G[key].items():
            a=np.array(sorted(v)); 
            if len(set(np.round(a[:,0],1)))<3 or np.ptp(a[:,0])<9: continue
            A=np.c_[np.ones(len(a)),1/a[:,0]-1/a[:,0].mean()]; y=np.log(a[:,1]); cc,_,_,_=np.linalg.lstsq(A,y,rcond=None); rr=y-A@cc
            s2=max(float(rr@rr)/max(len(a)-2,1),.005**2); s=np.sqrt(np.linalg.inv(A.T@A)[1,1]*s2)
            g.append((cc[1]*R/1000,s*R/1000,float(a[:,0].mean()),float(cc[0]),doi,len(a)))
        if not g: continue
        Hg=med([x[0] for x in g]); Tg=med([x[2] for x in g]); sg=float(np.hypot(med([x[1] for x in g])/len(g)**.5,np.ptp([x[0] for x in g])/2/len(g)**.5 if len(g)>1 else 0))
        # calorimetric values closest in temperature
        c.sort(key=lambda x:abs(x[2]-Tg)); near=[x for x in c if abs(x[2]-Tg)<=abs(c[0][2]-Tg)+6]
        Hc=med([x[0] for x in near]); Tc=med([x[2] for x in near]); sc=float(np.hypot(med([x[1] for x in near])/len(near)**.5,np.ptp([x[0] for x in near])/2/len(near)**.5 if len(near)>1 else 0))
        d=Hg-Hc; s=float(np.sqrt(sg**2+sc**2+(.03*(Tg-Tc))**2)); lq=liquid_at(i,min(Tc,Tg))
        rows.append([i+'>'+j,CMP[i][0],CMP[j][0],half(i+'>'+j),'ion' if is_ionic(i) else 'HB' if hbond(i) else 'other','ion' if is_ionic(j) else 'HB' if hbond(j) else 'other',Tg,Tc,med([x[3] for x in g]),Hg,sg,Hc,sc,d,s,'/'.join(sorted({x[3] for x in near})),len(g),len(near),{True:'liq',False:'SOLID?',None:'?'}[lq],'/'.join(sorted({GM[(i,j,x[4])] for x in g})),';'.join(f'{x[4]}:{x[0]:.2f}' for x in g),';'.join(f'{x[4]}@{x[2]:.0f}K:{x[0]:.2f}' for x in near)])
    cols='key solute solvent half class_i class_j T_gamma T_cal ln_gamma H_slope s_slope H_cal s_cal d s cal_type n_gamma n_cal solute_state meth doi_gamma doi_cal'.split()
    tsv('R3_gibbs_helmholtz.tsv',cols,rows,'kJ/mol; H_slope = R dln(gamma_inf)/d(1/T); H_cal = calorimetric partial excess enthalpy at infinite dilution'); return rows
if __name__=='__main__':
    rows=main(); d=np.array([r[13] for r in rows]); s=np.array([r[14] for r in rows]); S,f=summary(d,s,'R3 all')
    for c in ('ion','HB','other'):
        m=np.array([r[5]==c for r in rows]); 
        if m.sum()>3: summary(d[m],s[m],'  solvent '+c)
    for t in ('sol','HE'):
        m=np.array([r[15]==t for r in rows]); summary(d[m],s[m],'  cal '+t)
    for r in sorted(rows,key=lambda r:-abs(r[13]))[:45]: print(f"{r[1][:28]:28s} in {r[2][:42]:42s} T={r[6]:.0f}/{r[7]:.0f} lng={r[8]:+.2f} Hs={r[9]:+.2f}({r[10]:.2f}) Hc={r[11]:+.2f}({r[12]:.2f}) d={r[13]:+.2f} s={r[14]:.2f} {r[15]} {r[18]} {r[19][:14]}")
