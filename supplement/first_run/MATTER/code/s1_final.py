"""S1: final table, pattern on three samples (A, B, sheets fetched after both were opened), failures."""
import sys; sys.path.insert(0,'code')
from lib import *
old={r['name'] for r in pickle.load(open('data/s1_rows_first3630.pkl','rb'))}
rows=pickle.load(open('data/s1_rows.pkl','rb'))
for r in rows:
    a=r['mraw'].split('D(')[0][:30]; r['lim']=bool(re.search(r'[><∼~≈»]',a)); r['d']=np.log(r['dm']/r['dc']); r['ex']=np.log(r['mlo']/r['chi']); r['de']=np.log(r['mhi']/r['clo'])
    m=re.search(r'\((0?\.?\d+)\)',r['mraw'][:14]); q=re.search(r'\d+\.(\d+)',r['mraw']); 
    r['sig']=(float(m.group(1))*(10**-len(q.group(1)) if '.' not in m.group(1) else 1)/r['dm'] if m and q else 0.0)
    r['set']='new' if r['name'] not in old else half(r['name'])
R=[r for r in rows if not r['lim']]; d=np.array([r['d'] for r in R]); s=mad(d)
print('sheets with both',len(rows),'without > < ~',len(R),'median %.5f se %.5f scatter %.4f'%(np.median(d),1.25*s/np.sqrt(len(d)),s))
for w in('A','B','new'):
    x=[r for r in R if r['set']==w]; dd=np.array([r['d'] for r in x]); D=np.array([r['dc'] for r in x]); line=[]
    for lo,hi in((0,2.89),(2.89,3.32),(3.32,30)):
        z=(D>=lo)&(D<hi); line.append('%.2f-%.2f: n%d %+.4f±%.4f'%(lo,hi,z.sum(),np.median(dd[z]),1.25*mad(dd[z])/np.sqrt(z.sum())))
    print(w,'n',len(x),' | '.join(line),' beyond +3s %d, -3s %d'%(np.sum(dd>3*s),np.sum(dd<-3*s)))
D=np.array([r['dc'] for r in R])
for lo,hi in((0,2),(2,2.4),(2.4,2.89),(2.89,3.32),(3.32,4.2),(4.2,5),(5,6),(6,8),(8,25)): z=(D>=lo)&(D<hi); print('   all D %.2f-%.2f n%4d %+.4f ± %.4f'%(lo,hi,z.sum(),np.median(d[z]),1.25*mad(d[z])/np.sqrt(z.sum())))
sg=np.array([r['sig'] for r in R]); ok=sg>0; print('with stated error n',ok.sum(),'beyond 2,3,5 stated',[round(float(np.mean(abs(d[ok])>k*sg[ok])),2) for k in(2,3,5)])
F=[r for r in R if abs(r['d'])>=3*s and abs(r['d'])>=4*np.hypot(s,r['sig'])]; print('failures',len(F),'too heavy',sum(r['d']>0 for r in F),'too light',sum(r['d']<0 for r in F))
# strict: lowest weighed above highest counted, own recalculation agrees with published count within 1.5 %
S=[r for r in F if r['ex']>4*np.hypot(s,r['sig']) and r['own'][0] and r['own'][1]/r['own'][0]<1.02 and abs(np.log(r['own'][0]/r['dc']))<0.02]
print('strict too heavy (fixed formula, our own count agrees):',len(S))
for r in sorted(S,key=lambda r:-r['ex']): print('   %-22s weighed %-14s counted %.3f own %.3f  excess %+.1f%%  %s'%(r['name'],r['mraw'][:14].strip(),r['dc'],r['own'][0],100*(np.exp(r['ex'])-1),r['formula'][:60]))
with open('data/s1_minerals.tsv','w') as g:
    g.write('name\tformula\tD_meas_text\tD_meas_low\tD_meas_high\tD_calc\tD_own_low\tD_own_high\tln_ratio\tsample\tyear_last_ref\n')
    for r in rows: g.write('\t'.join(str(x) for x in(r['name'],r['formula'].replace('\t',' '),r['mraw'][:40].strip(),r['mlo'],r['mhi'],r['dc'],r['own'][0],r['own'][1],round(r['d'],5),r['set'],r['year']))+'\n')
pickle.dump((R,F,S),open('data/s1_final.pkl','wb'))
