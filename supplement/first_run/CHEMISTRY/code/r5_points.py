import sys; sys.path.insert(0,'CHEMISTRY/code')
from r5_joint import *
rows=[]
for i in sorted(BYI):
    for (a,j,doi) in BYI[i]:
        if is_ionic(j): continue
        ser=[s for s in collect(i,.7) if s[0]==j and s[1]==doi]
        if not ser or len({x[1] for x in BYI[i]})<2: continue
        for x,T,u in ser[0][2]: rows.append([CMP[i][0],CMP[j][0],doi,INFO[(a,j,doi)][0],float(ser[0][3]),float(x),float(T)])
tsv('R5_points.tsv','crystal partner doi method Tm x_crystal T_liquidus'.split(),rows,'freezing points x>=0.7 used in the joint fits (ThermoML archive)'); print(len(rows))
