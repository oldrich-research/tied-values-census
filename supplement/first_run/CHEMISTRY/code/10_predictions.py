import sys; sys.path.insert(0,'CHEMISTRY/code')
from r2_cpe import *
W='XLYOFNOQVPJJNP-UHFFFAOYSA-N'
print('aqueous amines: slope of HE at x=0.1 and forced Cp at 353 K')
for nm in ('3-amino-1-propanol','2-(methylamino)ethanol','1-amino-2-propanol','2-(N,N-dimethylamino)ethanol','N-(2-aminoethyl)ethanolamine','4-morpholineethanol'):
    k=[k for k in CMP if CMP[k][0]==nm][0]; key=tuple(sorted((k,W))); x=.1 if key[0]==k else .9
    pts=sorted((h[0],h[2](x)[0],h[2](x)[1],h[1]) for h in HI[key]); 
    a=np.array([(p[0],p[1],np.hypot(p[2],.02*abs(p[1]))) for p in pts if 'jct.2007' in p[3] or 'jct.2015.06' in p[3]]); A=np.c_[np.ones(len(a)),a[:,0]-a[:,0].mean()]/a[:,2:3]; c=np.linalg.lstsq(A,a[:,1]/a[:,2],rcond=None)[0]; s=np.sqrt(np.linalg.inv(A.T@A)[1,1])
    for doi in {d for (kk,d,T,e) in C if kk==key and ('Mundhwa' in CIT[d][1] or 'Poozesh' in CIT[d][1])}:
        for T in (303.15,323.15,353.15):
            v=C.get((key,doi,round(T,1),False)); 
            if not v: continue
            m=[y for xx,y,mm,u in v if abs(xx-x)<.01]; pu=pure(k,T,doi)[0]; idl=.1*pu+.9*{303.15:75.30,323.15:75.32,353.15:75.61}[T]
            print(f"{nm[:28]:28s} T={T:.0f} measured {m[0]:.1f} ideal {idl:.1f} CpE meas {m[0]-idl:+.1f} | dHE/dT(298-333) {c[1]:+.1f}±{s:.1f} forced Cp {idl+c[1]:.1f}")
import r1_acoustic as a
for n in ('ethyl octanoate','ethyl heptanoate'):
    k=[k for k in CMP if CMP[k][0]==n][0]; f=a.tait(a.RH[k]['10.1021/acs.jced.7b00386']); 
    import csv
    r=[r for r in csv.DictReader((l for l in open(OUT+'/R1_acoustic.tsv') if l[0]!='#'),delimiter='\t') if r['name']==n][0]
    ka=float(r['kT_acoustic'])*1e-6; C0=.088; B=C0/ka-.1; T=float(r['T']); 
    pt=[(t,p,y) for t,p,y,u in a.RH[k]['10.1021/acs.jced.7b00386'] if abs(t-303.2)<.5]; r0=min(pt,key=lambda z:z[1])[2]; pm=max(pt,key=lambda z:z[1]); P=pm[1]/1000
    print(n,T,'kT direct',r['kT_direct'],r['s_kT'],'acoustic',r['kT_acoustic'],'rho0',r0,'at',P,'MPa measured',pm[2],'forced %.2f'%(r0/(1-C0*np.log((B+P)/(B+.1)))),'u papers',r['doi_u'],'cp',r['doi_cp'])
