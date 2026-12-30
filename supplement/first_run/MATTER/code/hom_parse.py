"""Parse Handbook of Mineralogy sheets: D(meas.), D(calc.), formula, cell, Z."""
import sys; sys.path.insert(0,'code')
from lib import *
import glob
MASS2=dict(MASS); MASS2.update(dict(Be=9.01218,Sc=44.9559,Y=88.9058,Nb=92.9064,Ta=180.948,Tl=204.383,Rh=102.906,Ru=101.07,Os=190.23,Ir=192.217,Au=196.967,Pr=140.908,Sm=150.36,Eu=151.964,Gd=157.25,Tb=158.925,Dy=162.5,Ho=164.93,Er=167.259,Tm=168.934,Yb=173.054,Lu=174.967,Th=232.038,Tc=98.))
def nums(s):
    """range or value -> (central, lo, hi, n)"""
    v=[float(x) for x in re.findall(r'(?<![\d.])(\d{1,2}\.\d{1,4})(?:\(\d+\))?',s)]
    return v
def parse(f):
    t=open(f,encoding='utf-8',errors='replace').read()
    t=t.replace('ﬁ','fi').replace('{','-').replace('–','-').replace('—','-')
    name=os.path.basename(f)[:-4]
    one=re.sub(r'\s+',' ',t)
    mm=re.search(r'D\(meas\.?\)?\s*[=:]\s*(.*?)(?=D\(calc|$)',one); mc=re.search(r'D\(calc\.?\)?\s*[=:]\s*(.{0,60})',one)
    if not mm or not mc: return dict(name=name,why='noD',text=one[:80])
    a=mm.group(1)[:120]; b=mc.group(1)
    cell=re.search(r'Cell Data:(.{0,400}?)Z\s*=\s*([\d.]+|n\.d\.)',one)
    refs=re.findall(r'\((1[89]\d\d|20[0-2]\d)\)',one[one.find('Name:'):] if 'Name:' in one else '')
    head=one[:200]
    chem=re.search(r'Chemistry:(.{0,900}?)(?:Polymorphism|Occurrence|Mineral Group|Association)',one)
    return dict(name=name,meas=a,calc=b,mv=nums(a.split('D(')[0]),cv=nums(re.split(r'[A-Z][a-z]{3,}|2V|Optical',b)[0]),cell=cell.group(1).strip() if cell else '',Z=cell.group(2) if cell else '',year=max([int(x) for x in refs]) if refs else None,head=t.strip().split('\n')[0][:200],head2='\n'.join(t.split('\n')[:4])[:400],chem=chem.group(1)[:900] if chem else '',crys=(re.search(r'Crystal Data:\s*(.{0,40})',one) or [0,''])[1],size=len(one))
if __name__=='__main__':
    L=[parse(f) for f in sorted(glob.glob('raw/hom/*.txt'))]
    pickle.dump(L,open('data/hom.pkl','wb'))
    ok=[x for x in L if 'why' not in x]; both=[x for x in ok if x['mv'] and x['cv']]
    print('sheets',len(L),'with D fields',len(ok),'both numbers',len(both),'no meas',sum(not x['mv'] for x in ok))
    import random; random.seed(3)
    for x in random.sample(both,14): print(x['name'],'|',x['meas'][:50],'|',x['calc'][:30],'|',x['mv'],x['cv'],'|',x['cell'][-60:],x['Z'],x['year'],'|',x['head'][-60:].strip())
