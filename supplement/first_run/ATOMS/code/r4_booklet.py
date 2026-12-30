import re,pickle,numpy as np
from common import *
o,T,Z=pickle.load(open('../work/r4_out.pkl','rb')); col=['KL3','KL2','KM3','L3M5','L3M4','L2M4','L3N5','L2N4']
bad={(r['el'],r['line']):r for r in rd('../work/r4_lines.tsv')}; n=0;out=[]
for ln in open('../data/lit/xdb12.txt',encoding='utf8'):
    m=re.match(r'^\s*(\d+)\s+([A-Z][a-z]?)\s+(.*)$',ln)
    if not m or m.group(2) not in T: continue
    v=[x.replace(',','') for x in m.group(3).split()]
    if len(v)<3: continue
    try: v=[float(x) for x in v]
    except: continue
    t=T[m.group(2)]
    names=col if len(v)>=8 else ['KL3','KL2','KM3','L3M5','L3M4','L2M4'] if len(v)>=6 else ['KL3','KL2','KM3']
    for k,x in zip(names,v):
        if k in t:
            n+=1; d=t[k][0]-x
            dec=0.5*10**-(len(str(x).split('.')[1]) if x%1 else 0)
            if abs(d)/ (t[k][1]**2+dec**2)**.5>5 and abs(d)/x>1.0e-4: out.append((m.group(2),k,x,t[k][0],t[k][1],round(d,2),round(1e6*d/x),t[k][2],'loops force '+bad[(m.group(2),k)]['forced_by_loops_eV'] if (m.group(2),k) in bad else ''))
print(n,'lines in both tables'); [print(r) for r in out]
