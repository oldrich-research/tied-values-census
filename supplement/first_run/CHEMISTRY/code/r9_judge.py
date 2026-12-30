import sys; sys.path.insert(0,'CHEMISTRY/code')
from r9_kinetics import *
def per(r,Ts):
    l_,p_=r.split('='); re_,pr=[CAS[x] for x in l_.split('+')],[CAS[x] for x in p_.split('+')]
    F,B=side(f'{RAW}/kin/{r}.f.html',True),side(f'{RAW}/kin/{r}.r.html',True)
    for T in Ts:
        K=lnK(re_,pr,T); a,b=at(F,T),at(B,T); print(r,T,'lnK %.2f'%K[0],'f',{k:'%.2e'%np.exp(v) for k,v in a.items()},'r',{k:'%.2e'%np.exp(v) for k,v in b.items()},'forced f from r',{k:'%.2e'%np.exp(v+K[0]) for k,v in b.items()},'forced r from f',{k:'%.2e'%np.exp(v-K[0]) for k,v in a.items()})
per('C2H5+HI=C2H6+I',(514,554,600)); per('C2H5+HBr=C2H6+Br',(330,477,600)); per('CH3+NH3=CH4+NH2',(400,443,500)); per('Cl+CHCl3=HCl+CCl3',(310,391,430)); per('Cl+Br2=BrCl+Br',(293,)); per('H+Br2=HBr+Br',(1400,1496)); per('C2H3+HCl=C2H4+Cl',(300,)); per('OH+Cl2=HOCl+Cl',(298,))
for i,v in KD.items():
    if i.startswith(('1961BRI','1959CHR','1993VOG')) or ('C 2 H 4' in v['reaction'] and 'Cl' in v['reaction']): print(i,v['reaction'],'|',v['dtype'][:60],'|',v['expr'])
