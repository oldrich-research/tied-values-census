import pickle,glob,re,numpy as np
from common import *
from collections import Counter,defaultdict
o,T,Z=pickle.load(open('../work/r4_out.pkl','rb')); TH={}
for f in glob.glob('../data/xray/*.tsv'):
    for ln in open(f,encoding='latin-1'):
        c=ln.rstrip('\n').split('\t')+['']*6
        if len(c)>15 and c[0] in Z and c[3]: TH[(c[0],c[2].strip())]=(float(c[3]),float(c[4] or 0))
p=np.array([x['pull'] for x in o]);d=np.array([x['d'] for x in o]);q=np.percentile(p,[16,84]);s=max(1,(q[1]-q[0])/2);S=1.4826*np.median(abs(d-np.median(d)))
fl=[x for x in o if abs(x['pull'])/s>=4 and abs(x['d'])>=3*S]; print('R4 loops',len(o),'elements',len({x['el'] for x in o}),'s',s,'S',S,'fail',len(fl))
# per element and splitting: global fit of hole energies; which line leaves?
bad=Counter(); rows=[]
for e,t in T.items():
    L=[(k,v) for k,v in t.items() if 'edge' not in k]
    if len(L)<8: continue
    def fit(use):
        N=sorted({h for k in use for h in re.findall(r'[KLMNOP]\d?',k)}); A=np.zeros((len(use),len(N)));y=np.zeros(len(use));w=np.zeros(len(use))
        for i,k in enumerate(use):
            a,b=re.findall(r'[KLMNOP]\d?',k); A[i,N.index(a)]=1;A[i,N.index(b)]=-1;y[i]=t[k][0];w[i]=1/max(t[k][1],.02)
        x=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; return N,A,y,w,x
    use=[k for k,_ in L]
    while True:
        N,A,y,w,x=fit(use); r=(y-A@x)
        # leave one out via leverage
        Aw=A*w[:,None]; H=Aw@np.linalg.pinv(Aw.T@Aw)@Aw.T; h=1-np.diag(H); ok=h>1e-6
        z=np.where(ok,r*w/np.sqrt(np.clip(h,1e-9,None)),0); dl=np.where(ok,r/np.clip(h,1e-9,None),0)
        i=np.argmax(abs(z))
        if abs(z[i])<4.5 or len(use)<8: break
        k=use[i]; th=TH.get((e,k)); rows.append((e,Z[e],k,t[k][0],t[k][1],t[k][0]-dl[i],abs(dl[i]/z[i]),dl[i],z[i],th,t[k][2])); use.remove(k)
print('lines thrown out by the loops of their element (|z|>4.5):',len(rows))
with open('../work/r4_lines.tsv','w') as f:
    f.write('el\tZ\tline\tpublished_eV\tsigma\tforced_by_loops_eV\tsigma_forced\tdiff\tpull\ttheory_eV\tsigma_theory\ttheory_sides_with\tref\n')
    for r in sorted(rows,key=lambda r:-abs(r[8])):
        th=r[9]; side='loops' if th and abs(th[0]-r[5])<abs(th[0]-r[3]) else 'published' if th else ''
        sf=(max(r[6]**2-r[4]**2,0.01))**.5
        f.write('\t'.join(map(str,[r[0],r[1],r[2],r[3],r[4],round(r[5],2),round(sf,2),round(r[7],2),round(r[8],1),th[0] if th else '',th[1] if th else '',side,r[10]]))+'\n')
        print(r[0],r[1],r[2],'%.2f(%.2f)'%(r[3],r[4]),'loops force %.2f(%.2f)'%(r[5],sf),'diff %+.2f pull %+.1f'%(r[7],r[8]),'theory',th,side,r[10])
o=pickle.load(open('../work/r5_out.pkl','rb')); p=np.array([x['pull'] for x in o]);d=np.array([x['d'] for x in o]);q=np.percentile(p,[16,84]);s=(q[1]-q[0])/2;S=1.4826*np.median(abs(d-np.median(d)))
C=Counter();rest=[]
for x in o:
    if abs(x['pull'])/s>=4 and abs(x['d'])>=3*S:
        r=np.log10(np.exp(x['d'])); 
        if abs(r)>.9 and abs(r-round(r))<.06: C['lost exponent / factor 10']+=1
        elif x['corr']>.02 or re.match(r'[HDT]2|HD|DH|T2',x['mol']): C['H2 family, next Dunham terms or perturbed Rydberg states']+=1
        elif 'A 1Σ+' in x['state'] and re.search('H|D',x['mol']): C['alkali hydride A state, strongly anharmonic']+=1
        else: C['value or state wrong']+=1; rest.append((x['iso']+x['mol'],x['state'],x['Dstr'],'%.3g'%(4*x['Be']**3/x['we']**2),round(float(np.exp(x['d'])),2)))
print('R5 fates',C); print(rest)
