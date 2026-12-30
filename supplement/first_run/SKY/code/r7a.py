"""R7a: proper motion from timing (Hobbs 2004, Jankowski 2019) against interferometry (values in ATNF 2.9.0 with VLBI references)"""
import sys,re,collections,numpy as np
sys.argv=['x']; exec(open('code/r7_psr.py').read().split("if __name__=='__main__':")[0])
refs=collections.Counter(p['PMRA'][2] for p in P.values() if 'PMRA' in p and p['PMRA'][2]); print(refs.most_common(40))
def tab(fn,name):
    out=[];h=None;on=False
    for l in open(fn):
        if l.startswith('#Table') or l.startswith('#Name'): on=l.strip().endswith(name); h=None; continue
        if l.startswith('#') or not l.strip() or not on: continue
        x=l.rstrip('\n').split('\t')
        if h is None: h=x; k=0; continue
        k+=1
        if k<=2: continue
        out.append(dict(zip(h,[y.strip() for y in x])))
    return out
B={}; 
for n,p in P.items():
    for k in('PSRJ','PSRB'):
        if k in p: B[p[k][0]]=n
VL=set(sys.argv[1:]) or {'dgb+19','ccl+09','btgg02','hbb12','bfg+03','vcc+04','cbs+09','dtbr09','las82','hla93','fgl+92','bmk+90a','dbl+13','dvt+08','kvw+15','mwks+09','cvb+01','ccv+04','gtw+24','dds+23','lgi+20'}
H=[(r['PSRJ'],float(r['pmRA']),float(r['e_pmRA']),float(r['pmDE']),float(r['e_pmDE']),'H04',float(r['tRMSnw'] or 'nan')) for r in tab('raw/v_J_MNRAS_353_1311.tsv','/pulsars') if r['pmRA'] and r['pmDE'] and r['e_pmRA'] and r['e_pmDE']]
J=[(r['PSRJ'],float(r['pmRA']),float(r['e_pmRA']),float(r['pmDE']),float(r['e_pmDE']),'J19',np.nan) for r in tab('raw/v_J_MNRAS_484_3691.tsv','/table3') if r['pmRA']]
print(len(H),len(J)); rs=lambda x:1.4826*np.median(abs(x-np.median(x)))
for nm,L in(('Hobbs timing',H),('UTMOST positions/timing',J)):
    q=[];rows=[]
    for n,a,ea,d,ed,_,rm in L:
        if n not in P or P[n].get('PMRA',('','',''))[2] not in VL: continue
        A,eA,ref=g(P[n],'PMRA'); D,eD,_=g(P[n],'PMDEC')
        if not np.isfinite(A+D+eA+eD): continue
        for x,y,s,c in((a,A,np.hypot(ea,eA),'ra'),(d,D,np.hypot(ed,eD),'dec')): q.append((x-y)/s); rows.append((abs(x-y)/s,n,c,x,y,s,ref))
    q=np.array(q); print(nm,'components',len(q),'pulsars',len(q)//2,'med p %.2f f %.2f'%(np.median(q),rs(q)) if len(q) else '','>2,3,5',[np.mean(abs(q)>k).round(3) for k in(2,3,5)] if len(q) else '')
    for r in sorted(rows,reverse=True)[:8]: print('   ',r)
