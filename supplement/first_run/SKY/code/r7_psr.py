"""R7b: |xdot/x| <= mu cot i (Kopeikin 1996) for all binary pulsars of the ATNF catalogue; R7c: intrinsic Pbdot, Pdot"""
import re,numpy as np
P={}; cur={}
def flush(c):
    if 'PSRJ' in c or 'PSRB' in c: P[c.get('PSRJ',c.get('PSRB'))[0]]=dict(c)
for l in open('raw/psr/psrcat_tar/psrcat.db',encoding='latin1'):
    if l.startswith('#'): 
        if 'CATALOGUE' in l: print(l.strip())
        continue
    if l.startswith('@'): flush(cur); cur={}; continue
    x=l.split()
    if len(x)<2: continue
    k=x[0]; v=x[1]; e=None; ref=x[-1] if len(x)>2 else ''
    if len(x)>=3 and re.fullmatch(r'\d+',x[2]):
        m=re.match(r'^[+-]?\d*\.?(\d*)(?:[eEdD]([+-]?\d+))?$',v)
        if m: e=int(x[2])*10.0**(-len(m.group(1)))*10.0**(int(m.group(2) or 0))
    cur.setdefault(k,(v,e,ref))
flush(cur)
def g(p,k):
    if k not in p: return np.nan,np.nan,''
    try: return float(p[k][0].replace('D','E').replace('d','e')),(p[k][1] if p[k][1] is not None else np.nan),p[k][2]
    except ValueError: return np.nan,np.nan,''
if __name__=='__main__':
    print(len(P),'pulsars'); K=set(k for p in P.values() for k in p); print(sorted(K))
    rows=[]
    for n,p in P.items():
        xd,exd,rx=g(p,'A1DOT'); x,_,_=g(p,'A1'); 
        a,ea,rm=g(p,'PMRA'); d,ed,_=g(p,'PMDEC')
        if np.isnan(a): a,ea,rm=g(p,'PMELONG'); d,ed,_=g(p,'PMELAT')
        if np.isnan(xd+x+a+d): continue
        mu=np.hypot(a,d); emu=np.hypot(np.nan_to_num(ea)*a,np.nan_to_num(ed)*d)/mu
        s,es,rs_=g(p,'SINI'); kin,ek,_=g(p,'KIN'); src='sini'
        if np.isfinite(kin): s=np.sin(np.radians(kin)); es=np.nan; src='KIN'
        if np.isnan(s):
            h3,_,_=g(p,'H3'); st,_,_=g(p,'STIG'); 
            if np.isfinite(st): s=2*st/(1+st*st); src='stig'
        cot=np.sqrt(1-min(s,1)**2)/s if np.isfinite(s) else np.nan
        lim=1.5363e-16*mu*x*cot if np.isfinite(cot) else np.nan   # lt-s/s
        rows.append((n,xd,exd,x,mu,emu,s,es,src,lim,rx,g(p,'PB')[0]))
    print('with xdot, x, mu:',len(rows),' with inclination:',sum(np.isfinite(r[9]) for r in rows))
    for r in sorted(rows,key=lambda r:-(abs(r[1])/r[9]) if np.isfinite(r[9]) and r[9]>0 else 0):
        n,xd,exd,x,mu,emu,s,es,src,lim,rx,pb=r
        need=np.degrees(np.arctan(1.5363e-16*mu*x/abs(xd)))
        print(f"{n:12s} Pb {pb:9.3f} x {x:8.4f} xdot {xd:.3e}±{exd:.1e} mu {mu:6.2f} sini {s:.4f}±{es:.4f} {src} max {lim:.2e} ratio {abs(xd)/lim if lim==lim and lim>0 else np.nan:6.2f} excess {(abs(xd)-lim)/exd if exd==exd else np.nan:6.1f} i_max {need:5.1f} {rx}")
