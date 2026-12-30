import sys; sys.path.insert(0,'code')
from lib import *
import e1_sum,e23_sum,e6_sum
from labname import labname,canon
def w(fn,head,rows):
    with open('data/'+fn,'w') as g:
        g.write('\t'.join(head)+'\n')
        for r in rows: g.write('\t'.join('' if (isinstance(x,float) and not np.isfinite(x)) else ('%.6g'%x if isinstance(x,(float,np.floating)) else str(x)) for x in r)+'\n')
    print(fn,len(rows))
R=[]
for x in e1_sum.objs(e1_sum.rows):
    for p in x['per']:
        z=p[9]; near=[q for q in z if abs(q['T']-p[2])<.6]
        R.append((x['name'],x['formula'],p[2],p[0],p[1],near[0]['kTstat']*1e3,np.median([q['kTsound'] for q in near])*1e3,p[3][0],canon(labname(p[3][0])),p[3][1],p[7],';'.join(sorted({q['doi_w'] for q in near})[:6]),near[0]['cp'],near[0]['alpha'],near[0]['rho'],p[6],half(x['key'])))
w('e1_pure.tsv',['liquid','formula','T_K','ln_kTstatic_over_kTsound','sigma_stated','kT_static_per_GPa','kT_from_sound_per_GPa','doi_density','laboratory','method','p_span_MPa','doi_sound','cp_J_mol_K','alpha_per_K','rho_kg_m3','log10_viscosity_Pa_s','half'],sorted(R))
r=[q for q in pickle.load(open('data/e1m_rows.pkl','rb'))]; w('e1m_mixtures.tsv',['system','x1','T_K','ln_ratio','rel_err_fit','doi_density','doi_sound','kT_static'],sorted((q['name'],q['x'],q['T'],q['delta'],q['ekT'],q['doi_r'],q['doi_w'],q['kT']*1e3) for q in r))
r=pickle.load(open('data/ilt_rows.pkl','rb')); w('e1_new_ionic_liquids.tsv',['liquid','T_K','ln_ratio','rel_err_fit','density_paper','density_lab','sound_paper','sound_lab','kT_static_per_GPa','cp_source'],sorted((q['name'],q['T'],q['delta'],q['ekT'],q['auth_r'],q['last_r'],q['auth_w'],q['last_w'],q['kT']*1e3,q['cpsrc']) for q in r))
w('e23_clapeyron.tsv',['kind','compound','ln_Hcal_over_Hslope','sigma','H_slope_kJ','T_mean_K','H_cal_at_Tmean_kJ','T_cal_K','doi_pressure','method_pressure','source_calorimetry','method_calorimetry'],sorted((q['kind'],q['name'],q['delta'],q['sig'],q['Hcc']/1e3,q['Tm'],q['Hcal']/1e3,q['Tcal'],q['doi_p'],q['meth_p'],q['src'],q['mcal']) for q in e23_sum.rows if np.isfinite(q['delta'])))
r=pickle.load(open('data/e45_rows.pkl','rb')); w('e45_loop.tsv',['compound','Tm_K','ln_ps_over_pl','sigma','Hs_minus_Hl_kJ','sigma_kJ','Hfus_cal_kJ','doi_solid','doi_liquid','method_solid','method_liquid','gap_solid_K','gap_liquid_K'],sorted((q['name'],q['Tm'],q['dln'],q['e'],q['dH']/1e3,q['edH']/1e3,q['Hf']/1e3,q['doi_s'],q['doi_l'],q['ms'],q['ml'],q['gap_s'],q['gap_l']) for q in r))
r=pickle.load(open('data/e6v2_rows.pkl','rb'))+pickle.load(open('data/e6_rows.pkl','rb')); w('e6_freezing.tsv',['system','partner_key','ln_Hcal_over_Hcryo','sigma','Hcal_kJ','Hcryo_kJ','Tm_K','n','xmin','xmax','doi'],sorted((q['sys'],q['partner'],q['delta'],q['sig'],q['H']/1e3,q['Hc']/1e3,q['Tm'],q['n'],q['xmin'],q['xmax'],q['doi']) for q in r))
r=pickle.load(open('data/e7_rows.pkl','rb'))+pickle.load(open('data/e7m_rows.pkl','rb'))
w('e7_cp_pressure.tsv',['liquid','x1','T_K','slope_measured_rel_per_100MPa','err','slope_forced','kT_per_100MPa','ratio_excess_to_kT','doi_cp','method','doi_density'],sorted((q['name'],q.get('x',1.),q['T'],q['slope'],q.get('eslope',q.get('e')),q['forced'],q['kT'],-(q['slope']-q['forced'])/q['kT'],q.get('doi_c',q.get('doi')),q.get('meth_c',q.get('meth')),q['doi_r']) for q in r))
r=pickle.load(open('data/e8_rows.pkl','rb')); w('e8_diffusivity.tsv',['liquid','T_K','ln_a_rho_cp_over_lambda','a','lambda','rho','cp','doi_a','method_a','doi_lambda'],sorted((q['name'],q['T'],q['delta'],q['a'],q['lam'],q['rho'],q['cp'],q['doi_a'],q['meth_a'],q['doi_l']) for q in r))
r=pickle.load(open('data/e9_rows.pkl','rb')); w('e9_excess_cp.tsv',['system','T_K','dHE_dT','err','cpE','err','HE_J_mol','doi_HE','doi_cp','n_temperatures'],sorted((q['name'],q['T'],q['dHdT'],q['e1'],q['cpE'],q['e2'],q['HE'],q['doi_h'],q['doi_c'],q['nT']) for q in r))
r=[q for q in pickle.load(open('data/c1_rows.pkl','rb')) if 'err' not in q]; w('c1_causality.tsv',['dataset','type','n_points','lambda_min_um','lambda_max_um','k_max','max_dN','relative','lambda_at_max_um','sigma','reference'],sorted((q['f'],q['typ'],q['n'],q['lmin'],q['lmax'],q['kmax'],q['dnj'],q['rel'],q['lj'],q['se'],q['ref'].replace('\n',' ').replace('\t',' ')[:120]) for q in r))
# E7 by laboratory
P=[q for q in pickle.load(open('data/e7_rows.pkl','rb'))]; M=pickle.load(open('data/e7m_rows.pkl','rb')); AU=pickle.load(open('data/authors.pkl','rb'))
def grp(doi):
    a=' '.join(AU.get(doi,([],))[0]); return 'Valladolid' if re.search('Segovia|Villama',a) else ("Xi'an" if re.search('He, M|Zhang, Y|Liu, X|Zheng|Liu, Y|Su, C|Lv, S',a) else ('DSC/other' ))
G=collections.defaultdict(lambda: collections.defaultdict(list))
for q in P: G[(grp(q['doi_c']),'flow' if 'Flow' in q['meth_c'] else 'other','pure')][(q['name'],q['doi_c'])].append(-(q['slope']-q['forced'])/q['kT'])
for q in M: G[(grp(q['doi']),'flow' if 'Flow' in q['meth'] else 'other','mix')][(q['name'],q['doi'])].append(-(q['slope']-q['forced'])/q['kT'])
for k,v in sorted(G.items()):
    m=np.array([np.median(z) for z in v.values()]); print(k,'sets',len(m),'mean ratio %.2f +- %.2f'%(m.mean(),m.std(ddof=1)/np.sqrt(len(m)) if len(m)>1 else np.nan),'median %.2f'%np.median(m),'positive %d'%np.sum(m>0),{a[0][:18]:round(float(np.median(z)),2) for a,z in v.items()})
# corrected cp at top pressure, Valladolid
rows=[]
seen=set()
for q in P:
    if grp(q['doi_c'])!='Valladolid': continue
    key_=(q['name'],q['doi_c'],q['T'])
    if key_ in seen: continue
    seen.add(key_); f=np.median([z['forced'] for z in P if (z['name'],z['doi_c'],z['T'])==key_]); C=sorted(q['cps']); p0=C[0][0]; p1=C[-1][0]
    lo=np.median([c for p,c in C if p<p0*1.05+50]); hi=np.median([c for p,c in C if p>p1*.97]); fc=lo*(1+f*(p1-p0)/1e5); rows.append((q['name'],q['T'],p1/1e3,lo,hi,fc,100*(hi/fc-1),q['doi_c']))
w('e7_forced_values_valladolid.tsv',['liquid','T_K','p_MPa','cp_0.1MPa_published','cp_p_published','cp_p_forced','published_minus_forced_percent','doi'],sorted(rows))
for r in sorted(rows): print('  %-24s T%.0f %.0f MPa published %.1f forced %.1f (%+.1f%%)'%(r[0][:24],r[1],r[2],r[4],r[5],r[6]))
