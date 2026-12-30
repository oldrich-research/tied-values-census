"""New objects: ILThermo sets whose paper is not in ThermoML -> E1 with frozen definitions."""
import sys; sys.path.insert(0,'code')
from lib import *
import gzip,glob
from e1 import tait_fit
from multiprocessing import Pool
L={}
for k in ('JYHK','jBwV','Qneg'):
    for r in json.load(open('raw/ilt/list1_%s.json'%k))['res']: L.setdefault(r[0],(k,r))
def load(s):
    f='raw/ilt/%s.json.gz'%s
    if not os.path.exists(f): return None
    d=json.loads(gzip.open(f,'rt').read()); H=[h[0] if isinstance(h,list) else h for h in d.get('dhead',[])]
    return d,H
def table(d,H):
    iT=next((i for i,h in enumerate(H) if 'Temperature' in str(h)),None); ip=next((i for i,h in enumerate(H) if 'Pressure' in str(h)),None); iv=len(H)-1
    T=[];p=[];v=[];u=[]
    for row in d['data']:
        try:
            T.append(float(row[iT][0])); p.append(float(row[ip][0]) if ip is not None else 101.325); v.append(float(row[iv][0])); u.append(float(row[iv][1]) if len(row[iv])>1 and row[iv][1] else np.nan)
        except (ValueError,IndexError,TypeError): pass
    return map(np.array,(T,p,v,u))
if __name__=='__main__':
    ex=[s for s in L if os.path.exists('raw/ilt/%s.json.gz'%s)]
    print('sets',len(ex)); d,H=load(ex[0]); print(H,d['ref'],d['data'][0])
def build():
    D=collections.defaultdict(list);W=collections.defaultdict(list);C=collections.defaultdict(list);MW={}
    for s in ex:
        k,r=L[s]
        try: d,H=load(s)
        except Exception: continue
        try: T,p,v,u=table(d,H)
        except TypeError: continue
        nm=r[8]; yr=int((re.search(r'\((\d{4})',r[1]) or [0,'0'])[1]); cp=d.get('components') or [{}]
        try: MW[nm]=float(cp[0].get('mw'))
        except (TypeError,ValueError): pass
        full=d['ref'].get('full','') if isinstance(d['ref'],dict) else str(d['ref'])
        rec=dict(T=T,p=p,v=v,yr=yr,auth=r[1],full=full,last=(full.split('(')[0].split(';')[-1]).strip(),set=s)
        {'jBwV':D,'JYHK':W,'Qneg':C}[k][nm].append(rec)
    return D,W,C,MW
def one(a):
    nm,ds,ws,cs,M=a; out=[]
    low=[(d['T'][d['p']<700],d['v'][d['p']<700]) for d in ds]
    for d in ds:
        T,p,v=d['T'],d['p'],d['v']; ok=(v>500)&(v<3000); T,p,v=T[ok],p[ok],v[ok]
        if len(v)<8 or len(set(np.round(p/1000,1)))<4 or np.ptp(p)<8000 or len(set(np.round(T)))<2: continue
        try: kT,rho0,err,rms,dq,x=tait_fit(T,p,v)
        except Exception: continue
        if rms>2e-3: continue
        for w in ws:
            z=(w['p']<700)&(w['v']>800)&(w['v']<3000)
            if not z.any(): continue
            tt=[t for t in sorted(set(np.round(w['T'][z],1))) if T.min()-1.5<=t<=T.max()+1.5]
            if not tt: continue
            t=min(tt,key=lambda q:abs(q-298.15)); ww=np.median(w['v'][z][abs(w['T'][z]-t)<0.06])
            al=[]
            for (a1,b1) in low:
                if len(a1)>=4 and np.ptp(a1)>=15 and a1.min()-6<=t<=a1.max()+6:
                    c=np.polyfit(a1-t,b1,2 if len(set(np.round(a1)))>=5 and np.ptp(a1)>=25 else 1)
                    if np.std(b1-np.polyval(c,a1-t))/b1.mean()<2e-3: al.append((-c[-2]/c[-1],c[-1]))
            if not al: continue
            a_,r_=np.median(np.array(al),axis=0)
            cv=[]
            for c in cs:
                m=(c['p']<700)&np.isfinite(c['T'])
                if m.sum()>=2 and c['T'][m].min()-12<=t<=c['T'][m].max()+12:
                    o=np.argsort(c['T'][m]); cv.append(np.interp(t,c['T'][m][o],c['v'][m][o]))
            src='m'
            if not cv:
                if not M: continue
                cv=[1.55*M]; src='e'   # typical 1.55 J/g/K for ionic liquids, 20 % of the 14 % term = 3 %
            cp=np.median(cv); ks=1/(r_*ww**2)*1e6; th=t*a_**2/(r_*cp/(M/1000))*1e6
            out.append(dict(name=nm,T=t,delta=np.log(kT(t)/(ks+th)),ekT=err(t)/kT(t),yr_r=d['yr'],auth_r=d['auth'],last_r=d['last'],yr_w=w['yr'],auth_w=w['auth'],last_w=w['last'],cpsrc=src,ncp=len(cv),kT=kT(t),span=np.ptp(p)/1000,rms=rms,w=ww,thf=th/(ks+th)))
    return out
if __name__=='__main__':
    D,W,C,MW=build(); print('ILs density',len(D),'sound',len(W),'cp',len(C)); jobs=[(k,D[k],W[k],C.get(k,[]),MW.get(k)) for k in D if k in W and MW.get(k)]
    with Pool(10) as p: rows=[r for o in p.imap_unordered(one,jobs) for r in o]
    pickle.dump(rows,open('data/ilt_rows.pkl','wb')); print('rows',len(rows),'ILs',len({r['name'] for r in rows}))
    import e1_sum
    old={x['name'].lower() for x in e1_sum.objs(e1_sum.rows)}
    new=[r for r in rows if (r['yr_r']>=2020 or r['yr_w']>=2020 or r['name'].lower() not in old) and r['ekT']<0.05]
    by=collections.defaultdict(list)
    for r in new: by[(r['name'],r['auth_r'],r['last_r'])].append(r)
    O=[]
    for k,v in sorted(by.items(),key=lambda z:np.median([x['delta'] for x in z[1]])):
        d=np.median([x['delta'] for x in v]); O.append((d,k)); print('%-52s %-26s %-18s n%2d %+.4f cp:%s T%.0f span%.0f'%(k[0][:52],k[1][:26],k[2][:18],len(v),d,v[0]['cpsrc'],v[0]['T'],v[0]['span']))
    d=np.array([o[0] for o in O]); obj=collections.defaultdict(list)
    for q,k in O: obj[k[0]].append(q)
    e=np.array([np.median(v) for v in obj.values()]); print('NEW density papers',len(d),'liquids',len(e),'median %.4f mad %.4f'%(np.median(e),mad(e)),'beyond 0.075:',np.sum(abs(e)>0.075))
