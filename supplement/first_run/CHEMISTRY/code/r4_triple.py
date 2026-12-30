"""R4: vapour pressure of crystal and liquid must meet at the melting point; slopes must differ by the heat of fusion."""
from lib import *
from r5_liquidus import HF,TM,TR,hfus,med
P=collections.defaultdict(lambda: collections.defaultdict(list)); METH={}
for r in recs("ncomp=1 and prop='Vapor or sublimation pressure, kPa'"):
    ph=[x.split('#')[0] for x in r.phases]
    side='cr' if any('rystal' in x and 'liquid' not in x for x in ph) and not any('iquid' in x and 'crystal' not in x for x in ph) else ('liq' if ph and ph[0] in ('Liquid','Metastable liquid') else None)
    if side is None: continue
    for d in table(r):
        if d['T'] and d['y']>0: P[r.keys[0]][(side,r.doi)].append((d['T'],d['y'],(d['u'] or .05*d['y'])/2,ph[0])); METH[(r.keys[0],side,r.doi)]=r.method
DC={'cr':(-40.,40.),'liq':(-70.,40.)}
def curve(pts,side,Tf):
    a=np.array([(t,p,u) for t,p,u,_ in pts]); 
    if side=='cr': a=a[a[:,0]<=Tf+1.0]
    if len(a)<4 or np.ptp(a[:,0])<8: return None
    if side=='liq': 
        m=np.abs(a[:,0]-Tf)<=90; a=a[m]
        if len(a)<4 or np.ptp(a[:,0])<8: return None
    gap=(Tf-a[:,0].max()) if side=='cr' else max(a[:,0].min()-Tf,0)
    if gap>60: return None
    def f(dc):
        y=np.log(a[:,1])-dc/R*np.log(a[:,0]/Tf); A=np.c_[np.ones(len(a)),1/a[:,0]-1/Tf]; c,_,_,_=np.linalg.lstsq(A,y,rcond=None); rr=y-A@c
        # d ln p /dT = H/(R T^2); H(T)=H(Tf)+dc (T-Tf): with ln p = a + b(1/T-1/Tf) + dc/R ln(T/Tf) -> H(T)= -bR + dc*T => H(Tf) = -bR + dc*Tf
        s2=max(float(rr@rr)/(len(a)-2),1e-6); cov=np.linalg.inv(A.T@A)*s2
        return c[0],np.sqrt(cov[0,0]),(-c[1]*R+dc*Tf)/1000,np.sqrt(cov[1,1])*R/1000,np.sqrt(s2)
    dc,e=DC[side]; m=f(dc); hi=f(dc+e); lo=f(dc-e); su=float(np.median(a[:,2]/a[:,1]))
    return dict(lnp=m[0],s=float(np.sqrt(m[1]**2+((hi[0]-lo[0])/2)**2+su**2)),H=m[2],sH=float(np.sqrt(m[3]**2+((hi[2]-lo[2])/2)**2+(.01*m[2])**2)),rms=m[4],gap=float(gap),n=len(a),su=su,Tmid=float(a[:,0].mean()))
def main():
    rows=[];pair=[]
    for k in sorted(P):
        if not TM.get(k): continue
        Tf=max(med([t for d,t,ph in TM[k]]),0)
        cr={d:curve(v,'cr',Tf) for (s,d),v in P[k].items() if s=='cr'}; lq={d:curve(v,'liq',Tf) for (s,d),v in P[k].items() if s=='liq'}
        cr={d:v for d,v in cr.items() if v}; lq={d:v for d,v in lq.items() if v}
        if not cr or not lq: continue
        tr=[t for d,h,t,ph in TR.get(k,[]) if t and t<Tf-1]
        a=med([v['lnp'] for v in cr.values()]); b=med([v['lnp'] for v in lq.values()])
        def comb(D,key,s):
            v=[x[key] for x in D.values()]; o=[x[s] for x in D.values()]; return med(v),float(np.hypot(med(o)/len(v)**.5,np.ptp(v)/2/len(v)**.5 if len(v)>1 else 0))
        a,sa=comb(cr,'lnp','s'); b,sb=comb(lq,'lnp','s'); Hc,sHc=comb(cr,'H','sH'); Hl,sHl=comb(lq,'H','sH'); h=hfus(k)
        slope=(h[0] if h else max(Hc-Hl,5))*1000/(R*Tf*Tf)
        sT=max(np.ptp([t for d,t,ph in TM[k]])/2,.3)
        d=b-a; s=float(np.sqrt(sa*sa+sb*sb+(slope*sT)**2)); same=bool(set(cr)&set(lq))
        rows.append([k,CMP[k][0],half(k),molmass(CMP[k][1]),Tf,sT,b,sb,a,sa,d,s,d/slope,Hc,sHc,Hl,sHl,h[0] if h else None,h[1] if h else None,(Hc-Hl-h[0]) if h else None,float(np.sqrt(sHc**2+sHl**2+h[1]**2)) if h else None,max(tr) if tr else None,med([v['gap'] for v in cr.values()]),med([v['gap'] for v in lq.values()]),len(cr),len(lq),same,'/'.join(sorted({METH[(k,'cr',x)] for x in cr})),'/'.join(sorted({METH[(k,'liq',x)] for x in lq})),';'.join(f"{x}:{v['lnp']:.2f}" for x,v in cr.items()),';'.join(f"{x}:{v['lnp']:.2f}" for x,v in lq.items())])
    cols='key name half M Tfus s_T lnp_liq s_liq lnp_cr s_cr d s dT_cross Hsub s_Hsub Hvap s_Hvap Hfus s_Hfus dH s_dH T_transition gap_cr gap_liq n_cr n_liq same_paper meth_cr meth_liq doi_cr doi_liq'.split()
    tsv('R4_triple.tsv',cols,rows,'ln p in kPa at the melting temperature; d=ln(p_liq/p_cr); dT_cross=d/(Hfus/RT^2) in K; dH=Hsub-Hvap-Hfus kJ/mol'); return rows
if __name__=='__main__':
    rows=main(); d=np.array([r[10] for r in rows]); s=np.array([r[11] for r in rows]); S,f=summary(d,s,'R4 pressure')
    m=np.array([r[26] for r in rows]); summary(d[m],s[m],'  same paper has both'); summary(d[~m],s[~m],'  different papers')
    q=[r for r in rows if r[19] is not None]; dh=np.array([r[19] for r in q]); sh=np.array([r[20] for r in q]); summary(dh,sh,'R4 enthalpy')
    for r in sorted(rows,key=lambda r:-abs(r[10]))[:40]: print(f"{r[1][:40]:40s} Tf={r[4]:.1f} d={r[10]:+.2f} s={r[11]:.2f} dT={r[12]:+.1f} dH={r[19] if r[19] is None else round(r[19],1)} gaps {r[22]:.0f}/{r[23]:.0f} n{r[24]}/{r[25]} same={r[26]} {r[27][:22]} | {r[28][:22]} tr={r[21]}")
