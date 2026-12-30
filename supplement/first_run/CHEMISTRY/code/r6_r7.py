"""R6: lambda = a*rho*cp (pure liquids and mixtures of one composition). R7: van 't Hoff slope of sparing solubility against calorimetric heat of solution of the crystal."""
from lib import *
from r5_liquidus import med,frac,S as SOLUB,INFO,TM
from r3_gibbs_helmholtz import SOL,SM
low=lambda p:p is None or p<=1100
def grab(props,conv):
    D=collections.defaultdict(lambda: collections.defaultdict(list)); 
    for pr in props:
        for r in recs("ncomp=1 and prop=? and phase in ('Liquid','Metastable liquid')",(pr,)):
            M=molmass(CMP[r.keys[0]][1])
            for d in table(r):
                if d['T'] and low(d['p']) and M: D[r.keys[0]][(r.doi,r.method)].append((d['T'],conv(pr,d['y'],M),(d['u'] or .05*d['y'])/2/abs(d['y'])))
    return D
def at(D,T,win=1.0):
    out={}
    for k,v in D.items():
        a=np.array(sorted(v)); 
        if a[:,0].min()>T+win or a[:,0].max()<T-win: continue
        b=a[np.abs(a[:,0]-T)<=35]
        if len(b)==0: continue
        y=float(np.polyval(np.polyfit(b[:,0]-T,b[:,1],2 if len(set(b[:,0]))>=5 else 1),0)) if len(set(b[:,0]))>=2 else float(np.median(b[:,1]))
        out[k]=(y,float(np.median(b[:,2])))
    return out
def r6():
    L=grab(['Thermal conductivity, W/m/K'],lambda p,y,M:y); A=grab(['Thermal diffusivity, m2/s'],lambda p,y,M:y)
    C=grab(['Molar heat capacity at constant pressure, J/K/mol','Molar heat capacity at saturation pressure, J/K/mol'],lambda p,y,M:y/M*1000); RHO=grab(['Mass density, kg/m3'],lambda p,y,M:y)
    rows=[]
    for k in sorted(set(L)&set(A)&set(C)&set(RHO)):
        for T in [298.15]+[298.15+s*j for j in range(1,150) for s in (1,-1)]:
            l,a,c,r=(at(D[k],T) for D in (L,A,C,RHO))
            if l and a and c and r: break
        else: continue
        f=lambda D:(med([v[0] for v in D.values()]),float(np.hypot(med([v[1] for v in D.values()])/len(D)**.5,np.ptp([v[0] for v in D.values()])/2/len(D)**.5/med([v[0] for v in D.values()]))))
        shared={x[0] for x in l}&{x[0] for x in a}
        (lv,sl),(av,sa),(cv,sc),(rv,sr)=map(f,(l,a,c,r)); pr=av*cv*rv
        rows.append([k,CMP[k][0],half(k),T,lv,sl,av,sa,cv,sc,rv,pr,float(np.log(lv/pr)),float(np.sqrt(sl**2+sa**2+sc**2+sr**2)),len(l),len(a),len(c),bool(shared) and len(a)==len(shared),'/'.join(sorted({x[1] for x in l})),'/'.join(sorted({x[1] for x in a})),';'.join(x[0] for x in l),';'.join(x[0] for x in a),';'.join(x[0] for x in c)])
    tsv('R6_lambda.tsv','key name half T lambda s_lam a s_a cp_J_kgK s_cp rho a_rho_cp d s n_lam n_a n_cp same_run meth_lam meth_a doi_lam doi_a doi_cp'.split(),rows); return rows
def r7():
    rows=[]; by=collections.defaultdict(list)
    for (i,j,doi),v in SOLUB.items(): by[(i,j)].append((doi,v))
    for key in sorted(set(by)&set(SOL)):
        i,j=key; tm=[y for d,y,ph in TM.get(i,[])]; 
        cal=[(doi,T,v) for (doi,T),v in SOL[key].items()]
        g=[]
        for doi,v in by[key]:
            a=np.array([(x,t) for x,t,u in v]); a=a[(a[:,0]>0)&(a[:,0]<=.02)]
            if len(set(np.round(a[:,1],1)))<4 or np.ptp(a[:,1])<12: continue
            A=np.c_[np.ones(len(a)),1/a[:,1]-1/a[:,1].mean()]; y=np.log(a[:,0]); c,_,_,_=np.linalg.lstsq(A,y,rcond=None); rr=y-A@c; s=np.sqrt(np.linalg.inv(A.T@A)[1,1]*max(float(rr@rr)/max(len(a)-2,1),.01**2))
            g.append((-c[1]*R/1000,s*R/1000,a[:,1].mean(),float(np.exp(c[0])),doi,len(a)))
        if not g or not cal: continue
        T=med([q[2] for q in g]); H=med([q[0] for q in g]); s=float(np.hypot(med([q[1] for q in g])/len(g)**.5,np.ptp([q[0] for q in g])/2/len(g)**.5 if len(g)>1 else 0))
        cal.sort(key=lambda z:abs(z[1]-T)); near=[z for z in cal if abs(z[1]-T)<=abs(cal[0][1]-T)+4]
        hv=[med([x[1] for x in z[2]]) for z in near]; Tc=med([z[1] for z in near]); hc=med(hv)
        if tm and med(tm)<Tc+1: continue
        sc=float(np.hypot(max(med([med([x[2] for x in z[2]]) for z in near]),.01*abs(hc))/len(hv)**.5,np.ptp(hv)/2/len(hv)**.5 if len(hv)>1 else 0))
        rows.append(['>'.join(key),CMP[i][0],CMP[j][0],half('>'.join(key)),is_ionic(i),T,Tc,med([q[3] for q in g]),H,s,hc,sc,H-hc,float(np.sqrt(s*s+sc*sc+(.05*H)**2+(.1*(T-Tc))**2)),len(g),len(hv),med(tm) if tm else None,';'.join(q[4] for q in g),';'.join(sorted({z[0] for z in near}))])
    tsv('R7_solubility.tsv','key solute solvent half ionic T_sol T_cal x H_slope s_slope H_cal s_cal d s n_sol n_cal Tm doi_sol doi_cal'.split(),rows); return rows
if __name__=='__main__':
    a=r6(); d=np.array([r[12] for r in a]); s=np.array([r[13] for r in a]); m=np.array([r[17] for r in a]); summary(d,s,'R6 all'); summary(d[~m],s[~m],'  different runs')
    for r in sorted(a,key=lambda r:-abs(r[12])): print(f"{r[1][:40]:40s} T={r[3]:.0f} lam={r[4]:.4f} a={r[6]*1e8:.2f}e-8 cp={r[8]:.0f} rho={r[10]:.0f} pr={r[11]:.4f} d={r[12]:+.3f} s={r[13]:.3f} n{r[14]}/{r[15]}/{r[16]} same={r[17]} {r[18][:25]} | {r[19][:25]}")
    b=r7(); d=np.array([r[12] for r in b]); s=np.array([r[13] for r in b]); summary(d,s,'R7 all')
    for r in sorted(b,key=lambda r:-abs(r[12])): print(f"{r[1][:34]:34s} in {r[2][:20]:20s} T={r[5]:.0f}/{r[6]:.0f} x={r[7]:.1e} Hs={r[8]:.1f}({r[9]:.1f}) Hc={r[10]:.1f}({r[11]:.1f}) d={r[12]:+.1f} s={r[13]:.1f} n{r[14]}/{r[15]} ion={r[4]}")
