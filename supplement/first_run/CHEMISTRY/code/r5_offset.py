"""R5b: same theorem, other reading: with the slope fixed to the calorimetric H_fus, where does the freezing line end at x=1? delta = T_end - Tm (K); exact: 0."""
from lib import *
from r5_liquidus import S,INFO,TM,TR,hfus,med
from scipy.optimize import least_squares
def series(key,h,xmin=.7):
    i,j,doi=key; a=np.array(S[key]); pure=a[a[:,0]>=.99999]
    if len(pure): Tm=med(pure[:,1]); src='same'
    else:
        t=[y for d,y,ph in TM.get(i,[]) if d==doi]
        if t: Tm=med(t); src='paper'
        else: return None
    a=a[(a[:,0]>=xmin)&(a[:,0]<.9995)]
    tr=[t for d,hh,t,ph in TR.get(i,[]) if t and t<Tm-1]
    if tr: a=a[a[:,1]>max(tr)-.5]
    if len(a)<3 or 1-a[:,0].min()<.05 or a[:,0].max()<.8: return None
    H=h[0]*1000
    # ln x + A(1-x)^2 = -(H/R)(1/T-1/T0): unknown T0, A
    def T(p): 
        z=1/p[0]-R/H*(np.log(a[:,0])+p[1]*(1-a[:,0])**2); return 1/z
    f=least_squares(lambda p:T(p)-a[:,1],[Tm,0.],x_scale=[1,.5],loss='soft_l1')
    n=len(a); s2=max(2*f.cost/max(n-2,1),.15**2); cov=np.linalg.pinv(f.jac.T@f.jac)*s2
    sl=R*Tm*Tm/H  # K per unit mole fraction
    return dict(d=float(f.x[0]-Tm),s=float(np.sqrt(cov[0,0]+.2**2)),A=float(f.x[1]),Tm=Tm,n=n,xmax=float(a[:,0].max()),xmin=float(a[:,0].min()),sl=sl,src=src,rms=float(np.sqrt(np.mean((T(f.x)-a[:,1])**2))))
def mclass(m):
    m=m.lower()
    if m.startswith('dta') or 'dsc' in m or 'scanning' in m or 'calorim' in m: return 'DSC'
    if m.startswith('visobs') or 'visual' in m or 'dynamic' in m or 'synthetic' in m or 'polythermal' in m: return 'VIS'
    return 'other'
def main(hf=hfus,name='R5b_offset.tsv'):
    rows=[]
    for key in sorted(S):
        i,j,doi=key; h=hf(i)
        if not h: continue
        o=series(key,h)
        if not o: continue
        rows.append(['>'.join(key[:2]),CMP[i][0],CMP[j][0],half(i),doi,INFO[key][2],INFO[key][0],mclass(INFO[key][0]),'ion' if is_ionic(i) else 'mol','ion' if is_ionic(j) else 'mol',o['Tm'],o['src'],h[0],o['sl'],o['n'],o['xmin'],o['xmax'],o['d'],o['s'],o['A'],o['rms'],h[0]*1000/o['Tm']/R,INFO[key][1]])
    tsv(name,'pair crystal partner half doi year method mclass class_i class_j Tm Tm_src H_fus slope_K n xmin xmax delta s A rms Sfus_over_R phase'.split(),rows,'delta = end of freezing line at x=1 with slope fixed by calorimetric H_fus minus melting point (K)'); return rows
if __name__=='__main__':
    rows=main(); A=[r for r in rows if r[3]=='A']
    for lab,q in (('all n',rows),('half A',A)):
        for mc in ('DSC','VIS','other'):
            v=[r for r in q if r[7]==mc and r[8]=='mol' and r[9]=='mol']; 
            if len(v)<3: continue
            if lab=='all n': print('total',mc,len(v)); continue
            d=np.array([r[17] for r in v]); s=np.array([r[18] for r in v]); summary(d,s,f'{lab} {mc}'); print('    mean trimmed',np.round(np.mean(np.sort(d)[len(d)//10:-(len(d)//10) or None]),2),'neg/pos',(d<0).sum(),(d>0).sum())
