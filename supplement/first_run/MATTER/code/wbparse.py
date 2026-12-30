"""Parse WebBook gz pages: tables of vaporization, sublimation, fusion enthalpy, Tfus/Ttriple/Tboil/Tc."""
import sys; sys.path.insert(0,'code')
from lib import *
import gzip,glob,html
def cells(tr): return [html.unescape(re.sub(r'<[^>]*>','',c)).replace('\xa0',' ').strip() for c in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>',tr,re.S)]
def num(s):
    m=re.match(r'\s*(-?[\d.]+(?:[eE][-+]?\d+)?)\s*(?:±\s*([\d.]+))?',s)
    if not m: return None,None
    try: return float(m.group(1)),(float(m.group(2)) if m.group(2) else None)
    except ValueError: return None,None
def trange(s):
    x=[float(q) for q in re.findall(r'\d+\.?\d*',s)]
    return (np.mean(x[:2]) if x else None)
def parse(f):
    t=gzip.open(f,'rt',encoding='utf-8',errors='replace').read()
    o=dict(vap=[],sub=[],fus=[],pt={})
    m=re.search(r'<h1 id="Top">(.*?)</h1>',t,re.S); o['name']=re.sub('<[^>]*>','',m.group(1)).strip() if m else ''
    for tag,h in (('vap','Enthalpy of vaporization</h3>'),('sub','Enthalpy of sublimation</h3>'),('fus','Enthalpy of fusion</h3>')):
        i=t.find(h)
        if i<0: continue
        j=t.find('</table>',i)
        for tr in re.findall(r'<tr class="[^"]*">(.*?)</tr>',t[i:j],re.S):
            c=cells(tr)
            v,u=num(c[0]); 
            o[tag].append(dict(H=v,u=u,T=trange(c[1]) if len(c)>1 else None,Ts=c[1] if len(c)>1 else '',meth=c[2] if tag!='fus' and len(c)>2 else '',ref=c[3 if tag!='fus' else 2] if len(c)>(3 if tag!='fus' else 2) else '',com=c[-1]))
    # one dimensional
    i=t.find('aria-label="One dimensional data"')
    for tb in re.findall(r'<table class="data" aria-label="One dimensional data">(.*?)</table>',t,re.S):
        for tr in re.findall(r'<tr class="[^"]*">(.*?)</tr>',tb,re.S):
            c=cells(tr)
            if len(c)<5: continue
            v,u=num(c[1]); o['pt'].setdefault(c[0].replace(' ',''),[]).append((v,u,c[2],c[3],c[4],c[5] if len(c)>5 else ''))
    return o
if __name__=='__main__':
    D={}
    for f in glob.glob('raw/wb/*.gz'):
        o=parse(f)
        if o['vap'] or o['sub'] or o['fus'] or o['pt']: D[os.path.basename(f)[:27]]=o
    pickle.dump(D,open('data/wb.pkl','wb'))
    print(len(D),'with C vap',sum(any(x['meth']=='C' for x in o['vap']) for o in D.values()),'C sub',sum(any(x['meth']=='C' for x in o['sub']) for o in D.values()),'fus',sum(bool(o['fus']) for o in D.values()))
    print(collections.Counter(x['meth'] for o in D.values() for x in o['vap']).most_common(30))
    print(collections.Counter(x['meth'] for o in D.values() for x in o['sub']).most_common(30))
    print(collections.Counter(k for o in D.values() for k in o['pt']))
    k='UFWIBTONFRDIAS-UHFFFAOYSA-N'
    if k in D: print(D[k]['pt'],D[k]['sub'][:3])
