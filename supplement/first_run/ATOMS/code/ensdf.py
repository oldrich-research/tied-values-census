"""Parse ENSDF files -> pickled list of datasets (levels, gammas, alphas, comments). No comparison made here."""
import glob,pickle,re,os,sys
from pathlib import Path
D=Path(__file__).resolve().parent.parent/'data'/'ensdf'
NUM=re.compile(r'^[+-]?\d+\.?\d*(E[+-]?\d+)?$|^[+-]?\.\d+(E[+-]?\d+)?$')
def num(s,ds):
    """value, sigma(lo,hi) from ENSDF 'value','unc in last digits'; None if not numeric"""
    s=s.strip().replace(' ',''); ds=ds.strip()
    if not NUM.match(s): return None,None,None
    v=float(s); m=re.match(r'^([+-]?\d*)\.?(\d*)(?:E([+-]?\d+))?$',s)
    dec=len(m.group(2)); ex=int(m.group(3) or 0); u=10.0**(ex-dec)
    if re.fullmatch(r'\d+',ds): return v,int(ds)*u,int(ds)*u
    a=re.fullmatch(r'\+(\d+)-(\d+)',ds)
    if a: return v,int(a.group(2))*u,int(a.group(1))*u
    return v,None,ds or None
def parse(f):
    out=[];cur=None;last=None
    for ln in open(f,encoding='latin-1'):
        ln=ln.rstrip('\n').rstrip('\r').ljust(80)
        if not ln.strip():
            if cur: out.append(cur)
            cur=None;last=None;continue
        if cur is None:
            cur=dict(nuc=ln[0:5].strip(),id=ln[9:39].strip(),ref=ln[39:65].strip(),date=ln[74:80].strip(),file=os.path.basename(f),com=[],levels=[],free=[],P=[],N=[],hist='')
            idcont=True;last=None;continue
        cont,cf,rt=ln[5],ln[6],ln[7]
        if cf in 'cCdDtT' and cf!=' ':
            txt=ln[9:80].rstrip()
            tgt=last
            if last is None: cur['com'].append((rt,cont,txt))
            else: last['com'].append((rt,cont,txt))
            continue
        if cf!=' ': continue
        if cont not in ' 1':
            # continuation of data record
            if last is not None: last.setdefault('cont',[]).append(ln[9:80].rstrip())
            elif cont!=' ' and rt==' ' and not cur['levels']: cur['id']+=' '+ln[9:39].strip()
            continue
        if rt=='L':
            e=ln[9:19].strip(); v,lo,hi=num(e,ln[19:21])
            last=dict(E=v,dE=lo,Es=e,J=ln[21:39].strip(),T=ln[39:49].strip(),dT=ln[49:55].strip(),ms=ln[77:79].strip(),q=ln[79],flag=ln[76],com=[],g=[],a=[])
            cur['levels'].append(last)
        elif rt=='G':
            e=ln[9:19].strip(); v,lo,hi=num(e,ln[19:21]); ri,l2,h2=num(ln[21:29],ln[29:31])
            last=dict(E=v,dE=lo,Es=e,RI=ri,dRI=l2,RIs=ln[21:29].strip(),dRIs=ln[29:31].strip(),M=ln[31:41].strip(),CC=ln[55:62].strip(),flag=ln[76],q=ln[79],TI=ln[64:74].strip(),com=[])
            (cur['levels'][-1]['g'] if cur['levels'] else cur['free']).append(last)
        elif rt=='A':
            v,lo,hi=num(ln[9:19],ln[19:21]); ia,l2,_=num(ln[21:29],ln[29:31])
            last=dict(E=v,dE=lo,Es=ln[9:19].strip(),dEs=ln[19:21].strip(),IA=ia,dIA=l2,HF=ln[31:39].strip(),flag=ln[76],q=ln[79],com=[])
            if cur['levels']: cur['levels'][-1]['a'].append(last)
        elif rt=='P':
            cur['P'].append(ln.rstrip()); last=dict(com=cur['com'])if False else None
        elif rt=='N': cur['N'].append(ln.rstrip())
        elif rt=='H': cur['hist']+=ln[9:80].strip()
        elif rt in 'BE':
            last=dict(com=[]) if True else None
        elif rt in 'QX R': pass
    if cur: out.append(cur)
    return out
if __name__=='__main__':
    ds=[]
    for f in sorted(glob.glob(str(D/'ensdf.*[0-9]'))): ds+=parse(f)
    pickle.dump(ds,open(D.parent.parent/'work'/'ensdf.pkl','wb'))
    print(len(ds),'datasets',sum(len(d['levels']) for d in ds),'levels',sum(len(l['g']) for d in ds for l in d['levels']),'gammas')
    from collections import Counter
    c=Counter()
    for d in ds:
        i=d['id'].upper()
        k='B-' if 'B- DECAY' in i else 'EC' if ('EC DECAY' in i or 'B+ DECAY' in i) else 'IT' if 'IT DECAY' in i else 'A' if 'A DECAY' in i else 'NG-TH' if ('(N,G)' in i and ('TH' in i)) else 'NG' if '(N,G)' in i else 'ADOPTED' if 'ADOPTED' in i else 'other'
        c[k]+=1
    print(c)
