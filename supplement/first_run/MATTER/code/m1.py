"""M1: Curie-Weiss temperature, saturation field, ordering temperature of localised antiferromagnets."""
import csv,sys,numpy as np
sys.path.insert(0,'code')
from lib import half,mad
KB=0.671714  # muB/kB K/T
D=list(csv.DictReader(open('data/m1_magnets.tsv'),delimiter='\t'))
F={'triangular':2/3.,'triangular, distorted':2/3.,'honeycomb':.5,'square':.5,'chain':.5,'chain, alternating':.5,'diamond, bipartite':.5,'cubic, bipartite':None,'pyrochlore':.75,'kagome':2/3.,'garnet':2/3.}
Z={'triangular':6,'triangular, distorted':6,'honeycomb':3,'square':4,'chain':2,'chain, alternating':2,'diamond, bipartite':4,'pyrochlore':6,'kagome':4,'garnet':4}
out=[]
for r in D:
    f=lambda k: float(r[k]) if r[k] not in('',None) else np.nan
    S,g,th,eth,mid,H,eH,TN=[f(k) for k in('S','g','theta_K','e_theta','fit_mid_K','Hsat_T','e_Hsat','TN_K')]
    z=Z.get(r['net']); corr=2*th*th/(z*mid) if z else 0.   # finite-temperature bias of a linear fit (second-order high-T expansion, loose-packed lattice)
    thc=th+corr
    a=(S+1)*g*KB/3; Tmf=th+a*H; s=np.sqrt(max(eth,1. if S>=1.5 else 0.3)**2+(a*np.hypot(eH,0.25 if S>=2.5 else 0.05))**2)
    q=dict(r,Tmf=Tmf,sT=s,f=TN/Tmf if Tmf>0 else np.nan,pull=(TN-Tmf)/s,theta_c=thc)
    if F.get(r['net']) and th<0:
        rf=(S+1)/3*F[r['net']]; x=g*KB*H; q['ratio']=-th/x; q['forced']=rf; q['delta']=np.log(-th/x/rf); q['delta_c']=np.log(-thc/x/rf); q['sd']=np.hypot(eth/abs(th),eH/H); q['theta_forced']=-x*rf
    out.append(q)
A=[q for q in out if 'delta' in q]
print('M1a nets: n',len(A)); 
for q in sorted(A,key=lambda q:q['delta_c']): print('  %-20s %-22s S=%.1f theta %.1f(%s) forced %.1f  ln %+.2f corrected %+.2f +- %.2f'%(q['compound'],q['net'],float(q['S']),float(q['theta_K']),q['e_theta'],q['theta_forced'],q['delta'],q['delta_c'],q['sd']))
d=np.array([q['delta_c'] for q in A]); print('median %.3f se %.3f scatter %.3f positive %d of %d'%(np.median(d),1.25*mad(d)/np.sqrt(len(d)),mad(d),np.sum(d>0),len(d)))
def g_(l,c):
    x=np.array([q['delta_c'] for q in A if c(q)]); print('   %-34s n=%2d median %+.3f scatter %.3f'%(l,len(x),np.median(x),mad(x)) if len(x) else l)
g_('Gd (dipoles)',lambda q:q['ion']=='Gd3+'); g_('S=5/2, 3/2',lambda q:q['ion'] in('Mn2+','Fe3+','Cr3+')); g_('S=1, 1/2',lambda q:float(q['S'])<=1); g_('Hsat <= 7 T',lambda q:float(q['Hsat_T'])<=7); g_('Hsat > 7 T',lambda q:float(q['Hsat_T'])>7)
B=[q for q in out if np.isfinite(q['pull']) and float(q['S'])>=1.5]
print('M1b bound: n',len(B))
for q in sorted(B,key=lambda q:-q['pull']): print('  %-20s %-13s theta %+6.1f  Hsat %5.2f  TN %5.1f  T_mf %6.1f +- %.1f  TN/T_mf %s  excess %+.1f sigma'%(q['compound'],q['class'],float(q['theta_K']),float(q['Hsat_T']),float(q['TN_K']),q['Tmf'],q['sT'],'%.2f'%q['f'] if q['f']==q['f'] and 0<q['f']<3 else ' > 3',q['pull']))
ok=[q for q in B if q['f']==q['f'] and q['f']<1.3 and '2018' not in q['compound']]
def h_(l,c):
    x=np.array([q['f'] for q in ok if c(q)]); print('   %-34s n=%2d median TN/Tmf %.2f scatter %.2f'%(l,len(x),np.median(x),mad(x)) if len(x) else l)
h_('all',lambda q:1); h_('Eu metals and semimetals',lambda q:q['ion']=='Eu2+' and q['class'] in('metal','semimetal')); h_('Eu insulators, semiconductors',lambda q:q['ion']=='Eu2+' and q['class'] in('insulator','semiconductor')); h_('Eu, theta > 0',lambda q:q['ion']=='Eu2+' and float(q['theta_K'])>0); h_('Eu, theta < 0',lambda q:q['ion']=='Eu2+' and float(q['theta_K'])<0); h_('other ions',lambda q:q['ion']!='Eu2+')
with open('data/m1_result.tsv','w') as w:
    k=['compound','ion','class','net','theta_K','Hsat_T','TN_K','Tmf','sT','f','pull','ratio','forced','delta','delta_c','theta_forced','source']; w.write('\t'.join(k)+'\n')
    for q in out: w.write('\t'.join(('%.4g'%q[x] if isinstance(q.get(x),(float,np.floating)) else str(q.get(x,''))) for x in k)+'\n')
