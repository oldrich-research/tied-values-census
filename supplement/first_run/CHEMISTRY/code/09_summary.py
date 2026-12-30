"""One table for all relations: n, median, scatter, shares beyond 2, 3, 5 stated errors, failures by the frozen bar."""
from lib import *
import csv
def rd(f): return [r for r in csv.DictReader((l for l in open(OUT+'/'+f,encoding='utf-8') if l[0]!='#'),delimiter='\t')]
out=[]
def add(name,rows,key,unit,dc='d',sc='s',flt=lambda r:True):
    q=[r for r in rows if r[dc] and r[sc] and flt(r)]; d=np.array([float(r[dc]) for r in q]); s=np.array([float(r[sc]) for r in q]); S=mad(d); p=np.abs(d)/s; h=np.abs(d)/np.hypot(s,S); f=(h>=4)&(np.abs(d)>=3*S)&(np.abs(d-np.median(d))>=3*S)
    out.append([name,unit,len(d),float(np.median(d)),S,float(np.median(s)),*(100*float(np.mean(p>k)) for k in (2,3,5)),int(f.sum()),'; '.join(key(r) for r,x in zip(q,f) if x)])
a=rd('R1_acoustic.tsv'); add('R1 acoustic closure, all liquids',a,lambda r:r['name'],'ln'); add('R1 molecular liquids',a,lambda r:r['name'],'ln',flt=lambda r:r['class']!='IL')
if os.path.exists(OUT+'/R1_IL.tsv'): add('R1 ionic liquids (ILThermo)',rd('R1_IL.tsv'),lambda r:r['name'],'ln')
b=rd('R2_cpe.tsv'); best={}
for r in b:
    if r['x1']=='0.5' and (r['key'] not in best or float(r['s'])<float(best[r['key']]['s'])): best[r['key']]=r
add('R2 CpE = dHE/dT, x=0.5',list(best.values()),lambda r:r['comp1']+'+'+r['comp2'],'J/K/mol')
c=rd('R3_gibbs_helmholtz.tsv')
def fix(r):
    r=dict(r); dT=abs(float(r['T_gamma'])-float(r['T_cal'])); 
    if r['solvent']=='water': r['s']=str(np.hypot(float(r['s']),.27*dT))
    return r
add('R3 Gibbs-Helmholtz at infinite dilution, as frozen',c,lambda r:r['solute']+' in '+r['solvent'],'kJ/mol')
add('R3 with water Cp bound, without associating solute in inert solvent',[fix(r) for r in c if not(r['class_i']=='HB' and r['class_j']=='other' and r['cal_type']=='HE')],lambda r:r['solute']+' in '+r['solvent'],'kJ/mol')
e=rd('R4_triple.tsv'); add('R4 triple point, pressures meet',e,lambda r:r['name'],'ln'); add('R4 triple point, heats close',e,lambda r:r['name'],'kJ/mol','dH','s_dH')
g=rd('R5_liquidus.tsv'); add('R5 single freezing lines',g,lambda r:r['crystal']+' / '+r['partner'],'ln')
h=rd('R5_joint.tsv'); add('R5 joint, molecular crystals',h,lambda r:r['crystal'],'ln',flt=lambda r:r['class']=='mol'); add('R5 joint, ionic crystals',h,lambda r:r['crystal'],'ln',flt=lambda r:r['class']=='ion')
add('R5 joint vs WebBook calorimetry',rd('R5_second_calorimetry.tsv'),lambda r:r['crystal'],'ln','d_lines_WB','s')
i=rd('R6_lambda.tsv'); add('R6 lambda = a rho cp, all',i,lambda r:r['name'],'ln'); add('R6 separate experiments',i,lambda r:r['name'],'ln',flt=lambda r:r['same_run']=='False')
add('R7 solubility slope',rd('R7_solubility.tsv'),lambda r:r['solute'],'kJ/mol'); add('R8 azeotrope shift',rd('R8_azeotrope.tsv'),lambda r:r['comp1']+'+'+r['comp2'],'kJ/mol')
if os.path.exists(OUT+'/R9_kinetics.tsv'): k=rd('R9_kinetics.tsv'); add('R9 detailed balance',k,lambda r:r['reaction'],'ln'); add('R9 at least 2 papers each side',k,lambda r:r['reaction'],'ln',flt=lambda r:min(int(r['n_f']),int(r['n_r']))>=2)
tsv('SUMMARY.tsv','relation unit n median scatter median_s pct_gt2s pct_gt3s pct_gt5s failures which'.split(),out)
for o in out: print(f"| {o[0]} | {o[2]} | {o[3]:+.3g} {o[1]} | {o[4]:.3g} | {o[5]:.3g} | {o[6]:.0f} / {o[7]:.0f} / {o[8]:.0f} | {o[9]} | {o[10][:170]} |")
