import sys; sys.path.insert(0,'CHEMISTRY/code')
from r5_labs import *
H=heats(); out=[]
for n,v in H.items():
    ad=[h for ref,full,h,u,m,meta,p in v if m and 'diabatic' in m and not meta]; ds=[(h,ref,u) for ref,full,h,u,m,meta,p in v if m and 'diabatic' not in m and not meta]
    if ad and ds:
        a=float(np.median(ad))
        for h,ref,u in ds: out.append((np.log(h/a),n,h,ref,a,int(re.search(r'\((\d{4})',ref).group(1))))
d=np.array([o[0] for o in out]); print(len({o[1] for o in out}),'salts',len(d),'DSC values against the adiabatic heat; median %.3f S %.3f'%(np.median(d),mad(d)),'below -0.2: %d, above +0.2: %d'%((d<-.2).sum(),(d>.2).sum()),'below -.05 %d above +.05 %d'%((d<-.05).sum(),(d>.05).sum()))
from scipy.stats import spearmanr,binomtest
print('year rho',spearmanr([o[5] for o in out],np.abs(d)),'sign test',binomtest(int((d<-.05).sum()),int((np.abs(d)>.05).sum())).pvalue)
for o in sorted(out): 
    if abs(o[0])>.12: print(f'{o[0]:+.2f} {o[1][:58]:58s} DSC {o[2]} {o[3]} adiabatic {o[4]}')
tsv('IL_dsc_vs_adiabatic.tsv','ln_ratio salt H_dsc ref H_adiabatic year'.split(),sorted(out))
