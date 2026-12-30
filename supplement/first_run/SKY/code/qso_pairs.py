"""third and fourth route: quasars (true parallax 0) and giant-companion pairs"""
import csv,glob,numpy as np
from scipy.optimize import least_squares
f=lambda x: float(x) if x not in('',None) else np.nan
rs=lambda x:1.4826*np.median(abs(x-np.median(x)))
Q=np.array([[f(r[k]) for k in('lb','bb','gm','n','sx','sr','sw','c2')] for fn in sorted(glob.glob('raw/qso_*.csv')) for r in csv.DictReader(open(fn))])
print('quasar files',len(glob.glob('raw/qso_*.csv')),'quasars',Q[:,3].sum())
l0=Q[:,0]*15; b0=Q[:,1]*5; ab=np.minimum(abs(b0),abs(b0+5))
def q(m,lab):
    if m.sum()==0: return
    sw=Q[m,6].sum(); inf=np.sqrt(Q[m,7].sum()/Q[m,3].sum()); x=1e3*Q[m,4].sum()/sw; raw=1e3*Q[m,5].sum()/sw; print(f"{lab:40s} N {Q[m,3].sum():8.0f} raw {raw:6.1f}  corrected {x:6.1f} ± {1e3*inf/np.sqrt(sw):.1f}"); return x
q(Q[:,3]>0,'all'); print('PREDICTIONS'); q((l0>=135)&(l0<225)&(ab<20),'l 135..225 |b|<20'); q((l0>=135)&(l0<225)&(ab>=45),'l 135..225 |b|>45'); q(((l0<90)|(l0>=270))&(ab>=10)&(ab<20),'l 270..90 |b| 10..20')
for lo,hi in((0,10),(10,15),(15,20),(20,30),(30,45),(45,90)):
    q((ab>=lo)&(ab<hi)&(l0>=150)&(l0<210),f'l 150..210 |b| {lo}..{hi}'); q((ab>=lo)&(ab<hi)&~((l0>=120)&(l0<240)),f'     rest    |b| {lo}..{hi}')
for lo in range(0,360,30): q((l0>=lo)&(l0<lo+30)&(ab<20),f'|b|<20 l {lo}..{lo+30}')
# pairs
R=[]
for fn in sorted(glob.glob('raw/wp_*.csv')):
    for r in csv.DictReader(open(fn)): R.append([f(r[k]) for k in('p1','e1','b1','g1','c1','p2','e2','b2','g2','c2','l','b','separation')])
A=np.array(R); p1,e1,b1,g1,c1,p2,e2,b2,g2,c2,l,b,sep=A.T; w1,w2=p1-b1,p2-b2; d=w1-w2; s=np.hypot(e1,e2); MG=g1+5*np.log10(np.maximum(w1,1e-3)/100)
ok=np.isfinite(d+s)&(abs(d)<5*s+.05)&(MG<2.5)&(abs(d)<.25*np.maximum(w1,.2)+3*s)
print('pair files',len(glob.glob('raw/wp_*.csv')),'pairs',len(A),'used',ok.sum(),'median b1-b2',1e3*np.median((b1-b2)[ok]))
def z(m,lab):
    m=m&ok
    if m.sum()<30: return
    E=np.hypot(s[m],.01); fn=lambda q:(d[m]-q[0])/E; o=least_squares(fn,[0.],loss='soft_l1'); f_=rs(o.fun); print(f"{lab:32s} N {m.sum():6d} giant - companion {1e3*o.x[0]:6.1f} ± {1e3*max(1,f_)/np.sqrt(np.sum(o.jac**2)):.1f} f {f_:.2f}")
a1=ok|~ok; z(a1,'all'); an=(l>=150)&(l<210)&(abs(b)<15); z(an,'l 150..210 |b|<15'); z(~an,'rest'); z((l>=120)&(l<240),'l 120..240'); z(~((l>=120)&(l<240)),'l rest'); 
for lo,hi in((1500,2000),(2000,3000),(3000,4100)): z((sep>=lo)&(sep<hi),f'separation {lo}-{hi}')
for lo,hi in((12.6,14),(14,15),(15,16),(16,18)): z((g2>=lo)&(g2<hi),f'companion G {lo}-{hi}')
for lo in range(0,360,60): z((l>=lo)&(l<lo+60),f'l {lo}..{lo+60}')
