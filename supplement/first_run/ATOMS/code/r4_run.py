"""R4 X-ray Ritz loops"""
from common import *
import glob,pickle
from collections import defaultdict
Z=dict((e,i+10) for i,e in enumerate("Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm".split()))
T=defaultdict(dict)
for f in glob.glob('../data/xray/*.tsv'):
    for ln in open(f,encoding='latin-1'):
        c=ln.rstrip('\n').split('\t')+['']*6
        if len(c)<16 or c[0] not in Z or not c[5]: continue
        if c[11].strip(): continue
        t=c[2].strip(); 
        if t not in T[c[0]] or float(c[6])<T[c[0]][t][1]: T[c[0]][t]=(float(c[5]),float(c[6]),c[12].strip())
out=[]
def split(e,a,b,c):
    """E(b)-E(a) hole difference measured with final hole c : (a c) line minus (b c) line"""
    t=T[e]
    def L(i,f):
        if i=='K' or f=='K': 
            k=('K'+(f if i=='K' else i)); return t.get(k)
        return t.get(i+f)
    x,y=L(a,c),L(b,c)
    if not x or not y: return None
    # for c=K : K a line = E_K-E_a ; splitting E_a-E_b = K b - K a
    v=(y[0]-x[0]) if c=='K' else (x[0]-y[0])
    return v,(x[1]**2+y[1]**2)**.5,x[2],y[2]
for (a,b,ref) in (('L2','L3','K'),('L1','L3','M3'),('L1','L2','M4'),('M4','M5','L3'),('M2','M3','K'),('N4','N5','L3')):
    for e in T:
        cs=['K','L1','L2','L3','M1','M2','M3','M4','M5','N1','N2','N3','N4','N5','N6','N7',' edge']
        q={c:split(e,a,b,c) for c in cs if c not in(a,b)}
        q={c:v for c,v in q.items() if v}
        if len(q)<2: continue
        r=ref if ref in q else min(q,key=lambda c:q[c][1])
        for c,v in q.items():
            if c==r: continue
            d=v[0]-q[r][0]; s=(v[1]**2+q[r][1]**2)**.5
            out.append(dict(el=e,Z=Z[e],pair=a+'-'+b,ref=r,c=c.strip(),val=v[0],sv=v[1],vref=q[r][0],sref=q[r][1],d=d,sig=s,pull=d/s,half=half(e),src=v[2]+'/'+v[3]+' vs '+q[r][2]+'/'+q[r][3]))
pickle.dump((out,dict(T),Z),open('../work/r4_out.pkl','wb'))
C=defaultdict(list)
for x in out: C[(x['pair'],x['c'])].append(x)
s,S=summary('all loops',[x['d'] for x in out],[x['pull'] for x in out])
for k,o in sorted(C.items()):
    if len(o)>=8: summary(k[0]+' via '+k[1],[x['d'] for x in o],[x['pull'] for x in o])
m=[x for x in out if x['pair']=='L2-L3' and x['ref']=='K']; s,S=summary('L2-L3 vs K',[x['d'] for x in m],[x['pull'] for x in m])
fl=sorted([x for x in out if abs(x['pull'])/max(1,s)>=4 and abs(x['d'])>=3*S],key=lambda x:-abs(x['pull']))
for x in fl[:40]: print(x['el'],x['Z'],x['pair'],'via',x['c'],'%.2f(%.2f) ref %s %.2f(%.2f) d=%+.2f pull=%+.1f'%(x['val'],x['sv'],x['ref'],x['vref'],x['sref'],x['d'],x['pull']),x['src'])
