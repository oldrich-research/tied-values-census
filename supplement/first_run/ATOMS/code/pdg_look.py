import sqlite3
c=sqlite3.connect('../data/pdgall-2026.0.sqlite')
q=c.execute("""select p.pdgid,p.description,count(m.id) from pdgid p left join pdgmeasurement m on m.pdgid_id=p.id
 where p.data_type='BR' and (p.description like '%) * G(%' or p.description like '%)*G(%' or p.description like '%) G(%/%total%' ) group by p.id""").fetchall()
from collections import Counter
print(len(q),Counter(r[0][:4] for r in q)); 
for r in q:
    if r[0][:4] in('M070','M071') : continue
    print(r)
