"""Huber-Herzberg constants from NIST WebBook pages -> TSV of states. No comparison."""
import re,html,glob,csv,os,sys
from collections import Counter
def cells(r):
    out=[]
    for x in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>',r,re.S):
        x=re.sub(r'<sup>\s*-(\d+)\s*</sup>',r'^-\1',x) if '10<sup>' in x else x
        raw=re.sub(r'<br ?/?>',' ',x)
        raw=re.sub(r'<a [^>]*href="#[^"]*"[^>]*>.*?</a>','',raw,flags=re.S) # footnotes
        raw=re.sub(r'<sub>',' _',raw)
        out.append(re.sub(r'\s+',' ',html.unescape(re.sub('<[^>]*>','',raw)).replace('\xa0',' ')).strip())
    return out
rows=[];k=0;bad=Counter()
names=dict((l.split('\t')[0],l.rstrip('\n').split('\t')[1:]) for l in open('../data/wb/ids.tsv'))
for f in sorted(glob.glob('../data/wb/C*.html')+glob.glob('../data/wb/[BR]*.html')):
    i=os.path.basename(f)[:-5]; t=open(f,encoding='utf8',errors='replace').read()
    m=re.search(r'Formula</a>:?</strong>\s*(.*?)</li>',t,re.S) or re.search(r'Formula.{0,60}?</strong>\s*(.*?)</li>',t,re.S)
    fm=re.sub('<[^>]*>','',m.group(1)).strip() if m else ''
    j=t.find('Constants of diatomic molecules'); 
    m=re.search(r'Diatomic constants for\s*(.*?)</',t,re.S); title=re.sub(r'\s+','',re.sub('<[^>]*>','',m.group(1).replace('<sup>','^').replace('</sup>','^'))) if m else ''
    for r in re.findall(r'<tr[^>]*>(.*?)</tr>',t[t.find('Diatomic constants for') if m else 0:],re.S):
        c=cells(r)
        if len(c)==13 and c[0]!='State': rows.append([i,names.get(i,['',''])[0],fm,title]+c)
        elif len(c)>3 and c[0]!='State': bad[len(c)]+=1
with open('../work/hh_raw.tsv','w') as g:
    w=csv.writer(g,delimiter='\t'); w.writerow('id name formula iso State Te we wexe weye Be ae ge De be re trans nu00'.split()); w.writerows(rows)
print(len(rows),'rows',bad.most_common(5),'pages',len(glob.glob('../data/wb/C*.html')))
print('with we,Be,De nonempty',sum(1 for r in rows if r[6] and r[9] and r[12]))
for r in rows[:3]+[x for x in rows if x[0]=='C630080'][-6:]+[x for x in rows if x[6] and x[9] and x[12]][:400:25]: print(r)
