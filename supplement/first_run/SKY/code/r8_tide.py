"""R8: two gauges on one sea: difference of sea-level trends = - difference of land motion. look|sealed|all [y0]"""
import sys,hashlib,numpy as np
mode=sys.argv[1] if len(sys.argv)>1 else 'look'; Y0=int(sys.argv[2]) if len(sys.argv)>2 else 1900
G=[]
for l in open('raw/midas.txt'):
    x=l.split(); G.append((x[0],float(x[24]),(float(x[25])+180)%360-180,float(x[10])*1e3,float(x[13])*1e3,float(x[4]),float(x[2]),float(x[3])))
gla=np.array([g[1] for g in G]); glo=np.array([g[2] for g in G])
def dist(a,b,c,d):
    a,b,c,d=map(np.radians,(a,b,c,d)); return 6371*2*np.arcsin(np.sqrt(np.sin((c-a)/2)**2+np.cos(a)*np.cos(c)*np.sin((d-b)/2)**2))
S=[]
for l in open('raw/rlr_annual/filelist.txt',encoding='latin1'):
    x=[y.strip() for y in l.split(';')]
    if x[6]=='Y': continue
    i,la,lo=int(x[0]),float(x[1]),float(x[2])
    try: Z=[r.split(';') for r in open(f'raw/rlr_annual/data/{i}.rlrdata')]
    except FileNotFoundError: continue
    y={int(z[0]):float(z[1]) for z in Z if float(z[1])>-9999 and z[2].strip()=='N' and int(z[0])>=Y0}
    if len(y)<15: continue
    D=dist(la,lo,gla,glo); k=[j for j in np.where(D<5)[0] if G[j][4]<1.5 and G[j][5]>=6]
    if not k: continue
    w=np.array([1/(G[j][4]**2+(.1*D[j])**2) for j in k]); u=np.array([G[j][3] for j in k]); um=np.sum(w*u)/w.sum(); eu=np.sqrt(1/w.sum())*max(1,np.sqrt(np.sum(w*(u-um)**2)/max(len(k)-1,1)))
    S.append((i,x[3],la,lo,y,um,eu,len(k),D[k].min(),x[4]))
la=np.array([s[2] for s in S]); lo=np.array([s[3] for s in S]); print(len(S),'gauges with GNSS')
def tr(t,v):
    t=np.array(t,float); v=np.array(v); A=np.c_[np.ones(len(t)),t-t.mean()]; b,*_=np.linalg.lstsq(A,v,rcond=None); r=v-A@b
    gap=np.diff(t)==1; r1=np.corrcoef(r[:-1][gap],r[1:][gap])[0,1] if gap.sum()>4 else 0; r1=min(max(r1,0),.9); return b[1],np.sqrt(r@r/(len(t)-2)/np.sum((t-t.mean())**2)*(1+r1)/(1-r1)),np.sqrt(r@r/(len(t)-2))
c=[]
for a in range(len(S)):
    D=dist(la[a],lo[a],la,lo)
    for b in np.where((D<300)&(np.arange(len(S))>a))[0]:
        t=sorted(set(S[a][4])&set(S[b][4]))
        if len(t)>=15: c.append((D[b],a,b,t))
c.sort(key=lambda x:x[0]); used=set(); out=[]
for D,a,b,t in c:
    if a in used or b in used: continue
    if D<1: continue
    used|={a,b}; T,eT,sd=tr(t,[S[a][4][y]-S[b][4][y] for y in t]); V=S[a][5]-S[b][5]; eV=np.hypot(S[a][6],S[b][6])
    if sd>60: continue
    out.append((S[a],S[b],D,len(t),t[0],t[-1],T,eT,V,eV,T+V,np.hypot(eT,eV),sd))
if mode!='all': out=[o for o in out if (hashlib.sha256(f'{o[0][0]}-{o[1][0]}'.encode()).digest()[0]<128)==(mode=='look')]
d=np.array([o[10] for o in out]); s=np.array([o[11] for o in out]); V=np.array([o[8] for o in out]); T=np.array([o[6] for o in out]); my=np.array([(o[4]+o[5])/2 for o in out]); n=np.array([o[3] for o in out]); D=np.array([o[2] for o in out])
rs=lambda x:1.4826*np.median(abs(x-np.median(x)))
p=d/s; print(mode,'independent pairs',len(d),'med d',np.median(d).round(3),'rsd',rs(d).round(2),'med s',np.median(s).round(2),'med p',np.median(p).round(2),'f',rs(p).round(2),'>2,3,5',[np.mean(abs(p)>k).round(3) for k in(2,3,5)])
m=abs(V)>1; print('pairs with land-motion difference >1 mm/yr:',m.sum(),'slope of -T on V (should be 1):',np.sum(-T[m]*V[m])/np.sum(V[m]**2),' median ratio',np.median(-T[m]/V[m]))
# does the discrepancy have the sign of the land motion? (gauge pillar sinking faster than GNSS etc.)
for lab,v,bb in(('mid year',my,(1900,1970,1985,1995,2005,2030)),('common yrs',n,(15,25,40,60,200)),('distance',D,(1,30,80,150,300))):
    for l,h in zip(bb[:-1],bb[1:]):
        k=(v>=l)&(v<h)
        if k.sum()>5: print(f'  {lab} {l}-{h} N {k.sum()} rsd {rs(d[k]):.2f} f {rs(p[k]):.2f} >3 {np.mean(abs(p[k])>3):.2f}')
f=max(1,rs(p)); 
if mode=='all':
    print('FAILURES')
    for j in np.argsort(-abs(p)):
        o=out[j]
        if abs(p[j])/f>4 and abs(d[j])>3*rs(d): print(f"  {o[0][1]} ({o[0][0]}) - {o[1][1]} ({o[1][0]}) {o[2]:.0f} km {o[4]}-{o[5]} n{o[3]} dRSL {o[6]:.2f}±{o[7]:.2f} dVLM {o[8]:.2f}±{o[9]:.2f} (A {o[0][5]:.1f} {o[0][7]}st, B {o[1][5]:.1f} {o[1][7]}st) d {o[10]:.2f} pull {p[j]/f:.1f}")
    with open('data/r8_pairs.tsv','w') as fo:
        fo.write('gaugeA\tidA\tgaugeB\tidB\tkm\ty0\ty1\tn\tdRSL_mm_yr\terr\tdVLM_mm_yr\terr\tsum\terr\n')
        for o in out: fo.write('\t'.join(map(str,(o[0][1],o[0][0],o[1][1],o[1][0],round(o[2],1),o[4],o[5],o[3],round(o[6],3),round(o[7],3),round(o[8],3),round(o[9],3),round(o[10],3),round(o[11],3))))+'\n')
