"""R6: products coupling*BR(f) versus BR(f) measured elsewhere. Collect rows only."""
import sqlite3,re,csv
c=sqlite3.connect('../data/pdgall-2026.0.sqlite')
desc={r[0]:r[1] for r in c.execute("select pdgid,description from pdgid where data_type='BR'")}
norm=lambda s:re.sub(r'\s+',' ',s).strip()
def meas(pid):
    out=[]
    for mid,ref,yr,tech,comm,evt in c.execute("""select m.id,r.document_id,r.publication_year,m.technique,m.comment,m.event_count from pdgmeasurement m join pdgreference r on r.id=m.pdgreference_id where m.pdgid=? order by m.sort""",(pid,)):
        ft=' | '.join(x[0] or '' for x in c.execute("select f.text from pdgmeasurement_footnote mf join pdgfootnote f on f.id=mf.pdgfootnote_id where mf.pdgmeasurement_id=?",(mid,)))
        for v in c.execute("select column_name,value,error_positive,error_negative,limit_type,used_in_average,used_in_fit,unit_text,value_text from pdgmeasurement_values where pdgmeasurement_id=? order by sort",(mid,)):
            if v[4] or v[1] is None or not v[2]: continue
            out.append(dict(ref=ref,yr=yr,tech=tech,comm=comm or '',ft=ft,v=v[1],ep=v[2],em=abs(v[3] or v[2]),avg=v[5],fit=v[6],unit=v[7],vt=v[8],col=v[0]))
    return out
out=[]
for pid,d in desc.items():
    d=norm(d)
    m=re.match(r'^G\((.+?) --> (.+?)\)(/G\(total\))? \* G\((.+?) --> (.+)\)/G\(total\)$',d)
    if not m: continue
    p1,f1,t1,p2,f2=m.group(1),m.group(2),m.group(3),m.group(4),m.group(5)
    coup=None
    cp=('e+ e-','gamma gamma')
    if p1==p2:
        if f1 in cp and f2 not in cp: coup,f,p=f1,f2,p1
        elif f2 in cp and f1 not in cp: coup,f,p=f2,f1,p1
        else: continue
        key='G' if not t1 else 'B'
    else:
        # product through feeding decay: second decays into first parent
        coup,f,p=(p2+' --> '+f2,f1,p1) if p1 in f2 else (p1+' --> '+f1,f2,p2); key='F'
    br=[k for k,x in desc.items() if norm(x)==f'G({p} --> {f})/G(total)']
    if not br: continue
    P=meas(pid)
    B=[x for b in br for x in meas(b)]
    for x in P: out.append([p,key,coup,f,'P',pid,x['ref'],x['yr'],x['tech'],x['v'],x['ep'],x['em'],x['unit'],x['avg'],x['fit'],x['comm'],x['ft']])
    for x in B: out.append([p,key,coup,f,'B',br[0],x['ref'],x['yr'],x['tech'],x['v'],x['ep'],x['em'],x['unit'],x['avg'],x['fit'],x['comm'],x['ft']])
H='parent key coup f side pdgid ref yr tech v ep em unit avg fit comm foot'.split()
with open('../work/pdg_rows.tsv','w') as g:
    w=csv.writer(g,delimiter='\t'); w.writerow(H); w.writerows([[str(x).replace('\n',' ').replace('\t',' ') for x in r] for r in out])
from collections import defaultdict,Counter
D=defaultdict(lambda:[0,0,0])
for r in out:
    k=(r[0],r[1],r[2],r[3]); 
    if r[4]=='P': D[k][0]+=1
    elif re.search(r'divid|reports \[|calculated|derived|using',r[16]): D[k][2]+=1
    else: D[k][1]+=1
C=Counter()
for k,v in D.items():
    if v[0] and v[1]: C[k[:3]]+=1
for k,v in C.most_common(40): print(v,k)
print(sum(C.values()))
