"""Fetch a large join in source_id ranges (archive limit: 50 000 rows, 60 s). chunks.py name 'SELECT ... WHERE cond' idcol 'count-from' target"""
import sys,os,csv,glob
sys.path.insert(0,'code')
from atap import atap
name,q,idc,frm,target=sys.argv[1:6]; target=int(target)
D=35184372088832*4096
if not os.path.exists(f'raw/{name}_hist.csv'):
    atap(f"select {idc}/{D} as b, count(*) as n from {frm} group by b",f'raw/{name}_hist.csv')
h=sorted((int(r['b']),int(r['n'])) for r in csv.DictReader(open(f'raw/{name}_hist.csv')))
print('total',sum(n for _,n in h),'max block',max(n for _,n in h))
ch=[];lo=h[0][0];s=0
for b,n in h:
    if s and s+n>target: ch.append((lo,b));lo=b;s=0
    s+=n
ch.append((lo,h[-1][0]+1))
print(len(ch),'chunks')
for lo,hi in ch:
    f=f'raw/{name}_{lo:03d}_{hi:03d}.csv'
    if os.path.exists(f): continue
    if atap(f"{q} and {idc}>={lo*D} and {idc}<{hi*D}",f) is None:
        mid=(lo+hi)//2
        if mid>lo:
            for a,b in((lo,mid),(mid,hi)): atap(f"{q} and {idc}>={a*D} and {idc}<{b*D}",f'raw/{name}_{a:03d}_{b:03d}.csv')
