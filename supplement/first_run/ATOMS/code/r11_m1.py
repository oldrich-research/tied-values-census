"""R11 (second pass): M1 decay inside a 2P (np^1, np^5) or 2D (nd^1) ground term: A = 2.69735e13 S/(g lam^3), S fixed by g_s; tau measured in traps and rings, lam by spectroscopy."""
import numpy as np
from common import wmean
C=2.697350e13; ae=1.15965218e-3
# relativistic one-electron correction dS/S ~ -c (Z-s)^2 fitted to Bilal et al. 2018 tables (n=2: Z=18,26; n=3: Z=26,42), correlation term interpolated from the same tables
def S(seq,Z,amm=True):
    if seq in('B','F'): sd=-9.96e-6*(Z-0.79)**2; sc=(0.00057 if seq=='B' else 0.00094)
    elif seq in('Al','Cl'): sd=-7.06e-6*(Z-5.32)**2; sc=(0.00147 if seq=='Al' else 0.00164)
    else: # 3d1 K-like: S0=12/5, one-electron term unknown to 0.3 %
        return 2.4*(1+(2*2*ae if amm else 0))*(1-0.003)
    q=0.00617 if amm else 0
    return 4/3+sd+sc+q
g={'B':4,'Al':4,'F':2,'Cl':2,'K':6}
# ion, seq, Z, lam_vac(A), sigma lam, tau_exp ms, sigma, lab, ref, A_E2
D=[('Cl XIII','B',17,None,None,21.2,0.6,'Livermore EBIT / ring','[24] in Froese Fischer 2016',0),
('Cl XIII','B',17,None,None,21.1,0.5,'Heidelberg ring','[24] in Froese Fischer 2016',0),
('Ar XIV','B',18,4413.795,.001,9.573,0.0082,'Heidelberg EBIT','Lapierre 2005/06',1.9e-3),
('Ar XIV','B',18,4413.795,.001,9.70,0.15,'Livermore EBIT','Traebert 2000',1.9e-3),
('Ar XIV','B',18,4413.795,.001,9.12,0.18,'Kingdon','Moehs & Church 1998',1.9e-3),
('Ar XIV','B',18,4413.795,.001,8.7,0.5,'NIST EBIT','Serpa 1998',1.9e-3),
('K XV','B',19,3446.3,1.3,4.47,0.10,'Livermore EBIT','Traebert 2001',5e-3),
('Ti XVIII','B',22,None,None,0.627,0.010,'Livermore EBIT','[28] in Froese Fischer 2016',0),
('Ar X','F',18,5534.802,.002,9.32,0.12,'Livermore EBIT','Traebert 2000',2.1e-3),
('Ar X','F',18,5534.802,.002,9.31,0.08,'NIST Penning trap','Brewer 2018',2.1e-3),
('Ar X','F',18,5534.802,.002,8.53,0.30,'Kingdon','1994',2.1e-3),
('Ar X','F',18,5534.802,.002,8.70,0.37,'Kingdon','1998',2.1e-3),
('K XI','F',19,4256.3,0.9,4.44,0.10,'Livermore EBIT','Traebert 2001',5e-3),
('Fe XIV','Al',26,5304.34,.06,16.726,0.015,'Heidelberg EBIT','Brenner 2007',1.49e-2),
('Fe XIV','Al',26,5304.34,.06,16.74,0.12,'Livermore EBIT','Beiersdorfer 2003',1.49e-2),
('Fe XIV','Al',26,5304.34,.06,17.52,0.29,'Kingdon','Moehs & Church 1999',1.49e-2),
('Fe XIV','Al',26,5304.34,.06,17.0,2.0,'Kingdon','Smith',1.49e-2),
('Fe X','Cl',26,6376.27,.04,14.2,0.2,'Heidelberg EBIT','Brenner 2009',1.52e-2),
('Fe X','Cl',26,6376.27,.04,14.41,0.14,'Heidelberg ring','Traebert 2004',1.52e-2),
('Fe X','Cl',26,6376.27,.04,13.64,0.25,'Kingdon','Moehs & Church 1999',1.52e-2),
('Co XI','Cl',27,5169,5,7.62,0.46,'Heidelberg ring','Traebert 2004',3.6e-2),
('Ni XII','Cl',28,4232.4,1.8,4.166,0.060,'Heidelberg ring','Traebert 2004',8e-2),
('Kr XVIII','K',36,6372,4,24.48,0.31,'NIST Penning trap','Guise 2014',0),
('Kr XVIII','K',36,6372,4,22.7,1.0,'NIST EBIT','2001',0)]
FF={'Cl XIII':(21.108,21.011),'Ti XVIII':(0.62704,0.62414)}   # Froese Fischer 2016 without / with AMM
out=[];print(f"{'ion':9s}{'seq':4s}{'tau_exp':>9s}{'±':>7s}{'tau+AMM':>9s}{'tau-AMM':>9s}{'d(+AMM)%':>10s}{'pull':>6s}{'d(-AMM)%':>10s}{'pull':>6s}  lab")
for ion,seq,Z,l,sl,t,s,lab,ref,E2 in D:
    if l is None: t0,t1=FF[ion]; st=0.003
    else:
        A=lambda a: C*S(seq,Z,a)/(g[seq]*l**3)+E2
        t1,t0=1e3/A(True),1e3/A(False); st=((3*sl/l)**2+(0.0005 if seq in 'BF' else .001 if seq in('Al','Cl') else .003)**2)**.5
    r1,r0=t/t1-1,t/t0-1; e=((s/t)**2+st**2)**.5
    out.append((ion,seq,t,s,t1,t0,r1,r0,e,lab,ref))
    print(f'{ion:9s}{seq:4s}{t:9.4g}{s:7.2g}{t1:9.4f}{t0:9.4f}{100*r1:+10.2f}{r1/e:+6.1f}{100*r0:+10.2f}{r0/e:+6.1f}  {lab} {ref}')
def comb(f,n): 
    q=[o for o in out if f(o)]; a=wmean([o[6] for o in q],[o[8] for o in q]); b=wmean([o[7] for o in q],[o[8] for o in q]); print(f'{n:52s} n={len(q)} with AMM {100*a[0]:+.2f}±{100*a[1]:.2f} % (birge {a[2]:.2f}); without {100*b[0]:+.2f}±{100*b[1]:.2f} %')
comb(lambda o:True,'all');comb(lambda o:o[9]=='Heidelberg EBIT','Heidelberg EBIT');comb(lambda o:o[9]!='Heidelberg EBIT','all others');comb(lambda o:o[9]=='Kingdon','Kingdon traps')
comb(lambda o:o[9] not in('Heidelberg EBIT','Kingdon'),'Livermore, NIST, storage ring'); comb(lambda o:o[1]=='F','F-like')
for o in out:
    if o[0] in('Ar XIV','Fe XIV') and o[9]=='Heidelberg EBIT': print(o[0],'missing decay rate %.3f +- %.3f 1/s'%(1e3/o[4]-1e3/o[2],1e3/o[2]*o[8]), 'forced tau %.4f ms'%o[4])
with open('../data/m1_lifetimes.tsv','w') as f:
    f.write('ion\tseq\ttau_exp_ms\tsigma_ms\ttau_forced_AMM_ms\ttau_noAMM_ms\trel_dev_AMM\trel_dev_noAMM\trel_sigma\tlab\tref\n'); [f.write('\t'.join(str(round(x,6)) if isinstance(x,float) else x if isinstance(x,str) else str(x) for x in o)+'\n') for o in out]
