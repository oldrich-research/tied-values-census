import csv,glob,numpy as np
fl=lambda x: float(x) if x and x.strip() not in('',) else np.nan
def tsv(fn):
    L=[l.rstrip('\n').split('\t') for l in open(fn) if not l.startswith('#') and l.strip()]; h=L[0]; return [dict(zip(h,x)) for x in L[3:]]
M={r['Seq'].strip():r for r in tsv('raw/sb9_main.tsv')}; G={}
for r in tsv('raw/sb9_orb.tsv'): G.setdefault(r['Seq'].strip(),[]).append(r)
seq={}
for a,b in csv.reader(open('data/sb9_gaia_ids.csv')): seq.setdefault(a,b)
rows=[]; seen=set()
for fn in sorted(glob.glob('raw/sb9dr4_*.csv')):
    for r in csv.DictReader(open(fn)):
        if not r['semi_amplitude_primary']: continue
        for o in G.get(seq[r['source_id']],[]):
            P9,K9,e9=fl(o['Per']),fl(o['K1']),fl(o['e']); P,K,eK=fl(r['period']),fl(r['semi_amplitude_primary']),fl(r['semi_amplitude_primary_error'])
            if not(P9>0 and K9>0) or abs(P9/P-1)>.01: continue
            eK9=max(fl(o['e_K1']) if fl(o['e_K1'])>0 else .03*K9,.01*K9)
            if K9/eK9<10 or K/eK<10: continue
            key=(r['source_id'],r['solution_type'],o['Ref'],K9)
            if key in seen: continue
            seen.add(key); 
            K2=fl(o['K2']); T0=fl(o['T0']); 
            rows.append(dict(id=r['source_id'],typ=r['solution_type'],nm=M[seq[r['source_id']]]['Name'].strip(),sp=M[seq[r['source_id']]]['Sp1'].strip(),P=P,P9=P9,K=K,eK=eK,K9=K9,eK9=eK9,K2=K2,e=fl(r['eccentricity']),ee=fl(r['eccentricity_error']),e9=e9,ee9=fl(o['e_e']),w=fl(r['arg_periastron']),w9=fl(o['omega']),ew=fl(r['arg_periastron_error']),ew9=fl(o['e_omega']),g=fl(r['center_of_mass_velocity']),g9=fl(o['V0']),ref=o['Ref'].strip(),gr=fl(o['Grade']),i=fl(r['inclination']),n=fl(r['rv_n_good_obs_primary']),T0=T0,gof=fl(r['gof'])))
A={k:np.array([r[k] for r in rows]) for k in rows[0]}
d=np.log(A['K']/A['K9']); s=np.hypot(A['eK']/A['K'],A['eK9']/A['K9']); p=d/s
def rs(x): return 1.4826*np.median(abs(x-np.median(x)))
sb1=~(A['K2']>0); good=~(A['gr']<3)
for nm,m in(('all',sb1|~sb1),('SB9 SB1',sb1),('SB9 SB2',~sb1),('SB1 P>3',sb1&(A['P']>3)),('SB1 P>3 grade ok',sb1&(A['P']>3)&good)):
    print(nm,'N',m.sum(),'objects',len(set(A['id'][m])),'med %.4f±%.4f rsd %.3f f %.2f'%(np.median(d[m]),1.25*rs(d[m])/m.sum()**.5,rs(d[m]),rs(p[m])),'>2,3,5',[round(np.mean(abs(p[m])>k),3) for k in(2,3,5)])
m=sb1&(A['P']>0.5); f=max(1,rs(p[m])); P=(d-np.median(d[m]))/(s*f); bad=m&(abs(P)>4)&(abs(d)>.12)
print('failures',bad.sum())
for j in sorted(np.where(bad)[0],key=lambda j:-abs(P[j])): print(A['nm'][j],A['sp'][j],A['id'][j],A['typ'][j][:14],'P %.3f/%.3f K %.2f±%.2f / %.2f±%.2f pull %.1f e %.2f±%.2f/%.2f w %.0f/%.0f gam %.1f/%.1f i %.0f n%d gof %.1f gr %s %s'%(A['P'][j],A['P9'][j],A['K'][j],A['eK'][j],A['K9'][j],A['eK9'][j],P[j],A['e'][j],A['ee'][j],A['e9'][j],A['w'][j],A['w9'][j],A['g'][j],A['g9'][j],A['i'][j],A['n'][j],A['gof'][j],A['gr'][j],A['ref'][j]))
import pickle; pickle.dump((rows,d,s,p),open('/tmp/r9.pkl','wb'))
