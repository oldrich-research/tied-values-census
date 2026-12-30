"""AME2020 Table I (input data against adjusted) -> TSV. Item, value, sigma, adjusted, sigma, v, Dg, signif, lab, F, ref, class"""
import re,csv
from collections import Counter
L=open('../data/ame_a.txt',encoding='utf8').read().split('\n')
s=next(i for i,l in enumerate(L) if 'Table I. Comparison of input data' in l)
num=r'[−-]?\d+(?:\.\d*)?'
rx=re.compile(rf'^(?P<item>.*?)\s+(?P<v>{num})\s+(?P<s>\d+(?:\.\d*)?)\s+(?:(?P<a>{num})(?P<ah>\#?)\s+(?P<as>\d+(?:\.\d*)?)(?P<ah2>\#?)\s+)?(?:(?P<vi>[−-]?\d+\.\d)\s+)?(?P<dg>[UBCoFDR1–−-]|\d\d?)\s*(?P<rest>.*)$')
rows=[];item=None;miss=[]
adj=None
for l in L[s+3:]:
    if re.search(r'^\s*Table II\. ',l): break
    if not l.strip() or l.strip().startswith('∗') or 'Chinese Physics' in l or l.strip().startswith('030002') : continue
    m=rx.match(l if l.startswith(' ') else ' '+l)
    if not m:
        if re.search(r'\d+\.?\d*\s+\d+.*\d\d[A-Z][a-zA-Z.]\d?\w',l): miss.append(l)
        continue
    it=m['item'].strip()
    f=lambda x: float(x.replace('−','-')) if x else None
    if it: item=it; adj=None
    if m['a']: adj=(f(m['a']),f(m['as']),bool(m['ah'] or m['ah2']))
    ref=re.search(r'(\d\d[A-Z][A-Za-z][\w.]*)',m['rest'])
    lab=re.search(r'\b([A-Z][A-Za-z]{1,2}\d?|[A-Z]\d{1,2}|[A-Z][A-Z]\d)\s+(\d\.\d)\s+\d\d[A-Z]',m['rest'])
    sig=re.match(r'^(\d+)\s+(\d+)\s',m['rest'])
    # reaction label
    rc=re.search(r'\(\s*([^()]*?)\s*\)',item); 
    c='mass' if not rc else re.sub(r'\s+','',rc.group(1))
    rows.append([item,f(m['v']),f(m['s']),*(adj if adj else (None,None,None)),f(m['vi']),m['dg'],sig.group(1) if sig else '',lab.group(1) if lab else '',lab.group(2) if lab else '',ref.group(1) if ref else '',c])
with open('../work/ame.tsv','w') as g:
    w=csv.writer(g,delimiter='\t'); w.writerow('item v s adj sadj est vi Dg signif lab F ref cls'.split()); w.writerows(rows)
print(len(rows),'missed',len(miss)); print(miss[:8]); print(Counter(r[7] for r in rows).most_common(30)); print(Counter(r[12] for r in rows if r[6] is not None).most_common(70))
