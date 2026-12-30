"""Per-paper residuals of R9: ln k_i minus the value forced by the other direction and K; grouped by laboratory tradition (exploratory)."""
from r9_kinetics import *
from scipy.stats import mannwhitneyu
main()
rows=[]
import csv
for r in csv.DictReader((l for l in open(OUT+'/R9_kinetics.tsv') if l[0]!='#'),delimiter='\t'):
    x=r['reaction']; l_,p_=x.split('='); re_,pr=[CAS[a] for a in l_.split('+')],[CAS[a] for a in p_.split('+')]
    F,B=side(f'{RAW}/kin/{x}.f.html',True),side(f'{RAW}/kin/{x}.r.html',True); refs={paper(e):e['ref'] for e in F+B}
    for t,E,O,sg in (('f',F,B,1),('r',B,F,-1)):
        for p in {paper(e) for e in E}:
            Ts=[T for T in np.unique(np.round(np.exp(np.linspace(np.log(200),np.log(3000),110)))) if at([e for e in E if paper(e)==p],T) and at(O,T)]+([298.] if at([e for e in E if paper(e)==p],298.) and at(O,298.) else [])
            if not Ts: continue
            T=Ts[len(Ts)//2]; K=lnK(re_,pr,T); own=at([e for e in E if paper(e)==p],T)[p]; oth=[v for q,v in at(O,T).items() if q!=p]
            if not oth or K is None: continue
            rows.append([x,t,p,T,own/np.log(10),float(own-(np.median(oth)+sg*K[0])),len(oth),bool(re.search(r'Benson|Rossi|Dobis|Leplat|Heneghan',refs[p])),int(p[:4]),refs[p][:160]])
tsv('R9_papers.tsv','reaction side paper T log_k residual n_other VLPR year ref'.split(),rows,'residual = ln k(paper) - ln k forced by median of the other direction (other papers) and K')
q=[r for r in rows if r[0]!='H+Br2=HBr+Br']; a=np.array([abs(r[5]) for r in q if r[7]]); b=np.array([abs(r[5]) for r in q if not r[7]]); print(len(rows),'papers; VLPR',len(a),'median |res| %.2f'%np.median(a),'others',len(b),'%.2f'%np.median(b),'p %.4f'%mannwhitneyu(a,b,alternative='greater').pvalue)
for r in rows:
    if r[7]: print(r[0],r[1],r[2],'T=%.0f res %+.2f'%(r[3],r[5]),r[9][:110])
# remove influence of VLPR reverse on others and show the largest other residuals
for r in sorted([r for r in q if not r[7]],key=lambda r:-abs(r[5]))[:14]: print('   other',r[0],r[1],r[2],'T=%.0f res %+.2f n_other %d'%(r[3],r[5],r[6]))
