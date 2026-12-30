import csv,glob,os,re
from collections import Counter,defaultdict
R=defaultdict(dict)
for f in glob.glob('../data/xray/*.tsv'):
    for ln in open(f,encoding='latin-1'):
        c=ln.rstrip('\n').split('\t')
        if len(c)<8 or c[0]=='Ele.' : continue
        c+=['']*13; 
        if c[5]: R[c[0]].setdefault(c[2],[]).append((float(c[5]),float(c[6] or 0),c[11].strip(),c[12].strip(),c[1]))
print(len(R)); cc=Counter()
for e,t in R.items():
    for a in t: cc[a]+=1
print(cc.most_common(60)); print(R['Pb'])
