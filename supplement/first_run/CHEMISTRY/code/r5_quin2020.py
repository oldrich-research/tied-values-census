"""New freezing lines of quinolinium salts (Molecules 2020, 25, 5687, full text from Europe PMC) through the frozen estimator."""
from r5_joint import *
import html
s=open(RAW+'/web/quin.xml',encoding='utf-8').read(); NEW=collections.defaultdict(list)
for m in re.finditer(r'<table-wrap.*?</table-wrap>',s,re.S):
    t=m.group(0); cap=re.sub(r'\s+',' ',html.unescape(re.sub('<[^>]+>','',(re.search(r'<caption>(.*?)</caption>',t,re.S) or [0,''])[1])))
    if not cap.startswith('Experimental (solid + liquid)') or 'heptane' in cap: continue
    cur=None
    for r in re.findall(r'<tr[^>]*>(.*?)</tr>',t,re.S):
        c=[re.sub(r'\s+',' ',html.unescape(re.sub('<[^>]+>','',z))).strip() for z in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>',r,re.S)]
        j=' '.join(c); g=re.search(r'\[(\w+)\]\[NTf2\] \(1\) \+ ([\w-]+) \(2\)',j)
        if g: cur=(g.group(1),g.group(2)); continue
        if cur is None: continue
        for a in (0,3):
            try: NEW[cur].append((float(c[a]),float(c[a+1])))
            except (ValueError,IndexError): pass
NAME={'BiQuin':('2-butylisoquinolinium bis',46.13),'BQuin':('1-butylquinolinium bis',44.14),'HQuin':('1-hexylquinolinium bis',63.54),'OQuin':('1-octylquinolinium bis',62.91)}
out=[]
for il,(nm,hc) in NAME.items():
    new=[]
    for (a,p),v in NEW.items():
        if a!=il: continue
        q=np.array(sorted(v,reverse=True)); T0=q[0,1]; z=q[(q[:,0]>=.7)&(q[:,0]<.9995)]
        if len(z)>=3: new.append((p,'2020',np.c_[z,np.full(len(z),.5)],T0,True))
    k=[k for k in BYI if CMP[k][0].startswith(nm)][0]; old=collect(k,.7)
    alc=[x for x in old if re.search(r'ol\b',CMP[x[0]][0])]; aro=[x for x in old if not re.search(r'ol\b|water',CMP[x[0]][0])]
    line=[il,hc]
    for lab,ser in (('old',old),('new2020',new),('old alcohols',alc),('old aromatics',aro)):
        for sA,sB in ((3,1.5),(8,4)):
            if len(ser)<1: line+=[None,None]; continue
            H,e,chi,n=joint(ser,sA=sA,sB=sB); line+=[H/1000,e*H/1000]
        print(il,'cal',hc,lab,len(ser),'lines  frozen priors %.1f±%.1f | loose priors %.1f±%.1f'%tuple(line[-4:]))
    out.append(line)
tsv('R5_quinolinium_2020.tsv',['salt','H_cal']+[f'{a}_{b}_{c}' for a in ('old','new2020','alcohols','aromatics') for b in ('frozen','loose') for c in ('H','s')],out,'kJ/mol')
