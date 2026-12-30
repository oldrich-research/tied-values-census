"""R9: k_f/k_r = K for bimolecular gas reactions (NIST kinetics database, ATcT 1.220 enthalpies, Burcat polynomials). See METHOD_R9.md."""
from lib import *
import glob,html,sys
R_=8.314462618
CAS=dict(H='12385136',O='17778802',OH='3352576',H2='1333740',O2='7782447',H2O='7732185',HO2='3170830',H2O2='7722841',CH3='2229074',CH4='74828',C2H5='2025561',C2H6='74840',C2H3='2669898',C2H4='74851',C2H2='74862',C2H='2122487',HCO='2597446',CH2O='50000',CO='630080',CO2='124389',CH3O='2143682',CH2OH='2597435',CH3OH='67561',N='17778880',NH='13774920',NH2='13770406',NH3='7664417',NO='10102439',NO2='10102440',N2O='10024972',N2='7727379',HNO='14332282',NO3='12033497',NCO='22400261',HNCO='75138',CN='2074875',HCN='74908',F='14762948',HF='7664393',F2='7782414',Cl='22537151',HCl='7647010',Cl2='7782505',ClO='14989301',HOCl='7790923',Br='10097322',HBr='10035106',Br2='7726956',HOBr='13517118',BrCl='13863417',I='14362448',HI='10034852',I2='7553562',S='7704349',SO='13827322',SO2='7446095',SO3='7446119',SH='13940211',H2S='7783064',OCS='463581',CS='2944050',CS2='75150',CH3Cl='74873',CH2Cl='6806868',CH3Br='74839',CH2Br='16519974',CH3I='74884',CHCl3='67663',CCl3='3170807',CCl4='56235',CBrCl3='75627',CF3='2264218',CHF3='75467',CF3Br='75638',CF3I='2314978',CF3Cl='75729',CH3F='593533',SiH3='13765441',SiH4='7803625',PH2='13765430',PH3='7803512',CH3S='7175759',CH3SH='74931',C2H5Cl='75003',O3='10028156')
# thermochemistry by CAS number (digits only)
AT={}
s=open(RAW+'/web/714658fe.dat',encoding='utf-8',errors='ignore').read()
for m in re.finditer(r'<button onclick="copyname.{0,200}?type="button">([^<]*?)</button>.*?class="DHf0">([^<]*)</span>.*?class="DHf298">([^<]*)</span>.*?class="Uncert">([^<]*)</span>.*?class="ATcTID">([^<]*)</span>',s,re.S):
    f,h0,h,u,i=m.groups(); f=html.unescape(f).strip(); cas,suf=(i.split('*')+[''])[:2]
    if suf=='0' and h and f.endswith('(g)'):
        ui=re.sub(r'[^\d.]','',html.unescape(u)); AT[cas.replace('-','')]=(f,float(h),float(ui) if ui else 0.)
BU={}
L=open(RAW+'/web/5521737f.dat',encoding='latin-1').read().splitlines(); cas=None
for i,l in enumerate(L):
    if re.match(r'^\d{2,7}-\d\d-\d\s*',l): cas=re.match(r'^(\d{2,7}-\d\d-\d)',l).group(1).replace('-','')
    if len(l)>=80 and l[79]=='1' and l[44:45]=='G' and i+3<len(L) and L[i+1][79:80]=='2':
        nm=l[:18].strip(); 
        if '+' in nm or '-' in nm[-1:] or 'EXCITED' in l[:24].upper() or 'singlet' in l.lower(): continue
        num=lambda t:[float(t[15*k:15*k+15].replace(' ','0').replace('N/A','0') if t[15*k:15*k+15].strip() else 0) for k in range(5)]
        try: a=num(L[i+1])+num(L[i+2])+num(L[i+3])
        except ValueError: continue
        if cas and cas not in BU: BU[cas]=(nm,a[:7],a[7:14])
def g_minus(cas,T):
    """(G(T)-H298)/R from the polynomials"""
    nm,hi,lo=BU[cas]
    def H(T): 
        a=hi if T>1000 else lo; return T*(a[0]+a[1]*T/2+a[2]*T**2/3+a[3]*T**3/4+a[4]*T**4/5)+a[5]
    def S(T):
        a=hi if T>1000 else lo; return a[0]*np.log(T)+a[1]*T+a[2]*T**2/2+a[3]*T**3/3+a[4]*T**4/4+a[6]
    return H(T)-H(298.15)-T*S(T)
MISS=collections.Counter()
def lnK(re_,pr,T):
    for c in re_+pr:
        if c not in AT: MISS['ATcT '+c]+=1; return None
        if c not in BU: MISS['Burcat '+c]+=1; return None
    dh=sum(AT[c][1] for c in pr)-sum(AT[c][1] for c in re_); u=np.sqrt(sum((AT[c][2]/2)**2 for c in set(re_+pr)))
    dg=sum(g_minus(c,T) for c in pr)-sum(g_minus(c,T) for c in re_)
    return -(dh*1000/R_+dg)/T,u*1000/R_/T,dh
def parse(f):
    s=open(f,errors='ignore').read(); out=[]
    parts=re.split(r'<font color="#0000ff" size="\+1"><b>([^<]+)</b></font>',s)
    for k in range(1,len(parts),2):
        sec=parts[k]
        for row in re.split(r'<tr bgcolor=',parts[k+1])[1:]:
            d=re.search(r'name="data\d+" value="([^"]*)"',row); o=re.search(r'name="order\d+" value="(\d+)"',row); idm=re.search(r'name="id\d+" value="([^"]*)"',row); ref=re.search(r"showRef\('(.*?)',event",row,re.S); ro=re.search(r'name="rro\d+" value="([^"]*)"',row)
            if not d or not idm: continue
            v=d.group(1).split(','); cas=re.findall(r'cbook\.cgi\?ID=(\d+)&amp;Units',row); 
            txt=row.split('→'); n1=len(re.findall(r'cbook\.cgi\?ID=(\d+)&amp;Units',txt[0])); 
            out.append(dict(sec=sec,id=idm.group(1),v=v,order=o.group(1) if o else '',re=cas[:n1],pr=cas[n1:],ref=html.unescape(re.sub('<[^>]+>','',ref.group(1))) if ref else '',rel=ro.group(1) if ro else '0',plain=re.sub(r'\s+',' ',html.unescape(re.sub('<[^>]+>','',row)))[-400:]))
    return out
def kval(e,T):
    v=e['v'] if len(e['v'])>=5 else e['v'][:3]+['0']+e['v'][3:]   # 4 fields: T1,T2,A,Ea (n omitted)
    try: t1,t2,A,n,E=[float(x) if x!='' else 0. for x in (v+['']*5)[:5]]
    except ValueError: return None
    if A<=0: return None
    return np.log(A)+n*np.log(T/298.)-E/R_/T
def rng(e):
    a=float(e['v'][0]); b=e['v'][1]; b=float(b) if b and float(b)>0 else a
    return (a,b)
KD=json.load(open(RAW+'/kind.json')) if os.path.exists(RAW+'/kind.json') else {}
DROP=collections.Counter()
def side(f,clean=False):
    E=[e for e in parse(f) if e['sec'].strip()=='Experiment' and e['order']=='2' and e['rel'] in('0','')]
    if not clean: return E
    out=[]
    for e in E:
        k=KD.get(e['id']); why=None
        if k:
            t=k['dtype'].lower(); q=k['reaction'].replace(' ','')
            if 'detailed balance' in t or 'reverse rate' in t: why='derived from the reverse rate'
            elif k['limit']: why='limit only'
            elif 'estimated' in t: why='estimated'
            elif re.search(r'\(1D|1Delta|1Sigma|v=|v>',q): why='excited state'
        if why: DROP[why]+=1; continue
        out.append(e)
    return out
def paper(e): return e['id'].split(':')[0]
def at(E,T):
    by=collections.defaultdict(list)
    for e in E:
        a,b=rng(e); w=4 if a==b else 1
        if a-w<=T<=b+w:
            k=kval(e,T)
            if k is not None: by[paper(e)].append(k)
    return {p:float(np.median(v)) for p,v in by.items()}
SEEN=set()
def main(verbose=True):
    rows=[]; nodata=[]
    names=sorted({os.path.basename(f)[:-7] for f in glob.glob(RAW+'/kin/*.f.html')})
    for r in names:
        F,B=side(f'{RAW}/kin/{r}.f.html',True),(side(f'{RAW}/kin/{r}.r.html',True) if os.path.exists(f'{RAW}/kin/{r}.r.html') else [])
        if not F or not B: nodata.append((r,len(F),len(B))); continue
        l_,p_=r.split('='); mir=frozenset((tuple(sorted(l_.split('+'))),tuple(sorted(p_.split('+')))))
        if mir in SEEN: continue
        re_,pr=[CAS[x] for x in l_.split('+')],[CAS[x] for x in p_.split('+')]
        # rows that carry species links must agree with the requested reaction (ground states); pages without links were chosen by reaction already
        F=[e for e in F if not e['re'] or sorted(e['re']+e['pr'])==sorted(re_+pr)]; B=[e for e in B if not e['re'] or sorted(e['re']+e['pr'])==sorted(re_+pr)]
        if not F or not B: nodata.append((r,'species mismatch',len(F),len(B))); continue
        SEEN.add(mir)
        best=None; grid=np.unique(np.r_[298.,np.round(np.exp(np.linspace(np.log(200),np.log(3000),110)))]); ok=[]
        for T in grid:
            a,b=at(F,T),at(B,T); m=min(len(a),len(b))
            if m: ok.append((T,a,b,m,len(a)+len(b)))
        if not ok: nodata.append((r,len(F),len(B),'no overlap')); continue
        M=max(o[3] for o in ok); c=[o for o in ok if o[3]==M]; mid=np.sqrt(ok[0][0]*ok[-1][0]); o=min(c,key=lambda o:abs(np.log(o[0]/mid)))
        def ev(o):
            T,a,b,_,_=o; K=lnK(re_,pr,T)
            if K is None: return None
            f=np.array(list(a.values())); g=np.array(list(b.values())); e=lambda v:max(.15,(mad(v) if len(v)>2 else (np.ptp(v)/2 if len(v)==2 else .15)))/len(v)**.5
            return np.median(f)-np.median(g)-K[0],np.sqrt(e(f)**2+e(g)**2+K[1]**2+.05**2),K,np.median(f),np.median(g)
        q=ev(o)
        if q is None: nodata.append((r,'no K')); continue
        lo,hi=ev(ok[0]),ev(ok[-1])
        rows.append([r,half(r),o[0],ok[0][0],ok[-1][0],len(o[1]),len(o[2]),float(q[3]/np.log(10)),float(q[4]/np.log(10)),float(q[2][0]/np.log(10)),float(q[2][2]),float(q[2][1]),float(q[0]),float(q[1]),float(lo[0]),float(hi[0]),';'.join(f'{p}:{v/np.log(10):.2f}' for p,v in o[1].items()),';'.join(f'{p}:{v/np.log(10):.2f}' for p,v in o[2].items())])
    tsv('R9_kinetics.tsv','reaction half T T_lo T_hi n_f n_r log_kf log_kr log_K dH298 s_lnK d s d_at_Tlo d_at_Thi papers_f papers_r'.split(),rows,'d = ln(kf/kr/K); k in cm3/molecule/s'); return rows,nodata
if __name__=='__main__':
    print(len(AT),'ATcT species',len(BU),'Burcat species'); rows,nd=main(); print(len(rows),'pairs; without both sides:',len(nd)); print([x for x in nd if 'no K' in x or 'species mismatch' in x]); print(MISS.most_common(12)); print('dropped entries',dict(DROP))
    if rows:
        d=np.array([r[12] for r in rows]); s=np.array([r[13] for r in rows]); S,f=summary(d,s,'R9'); m=np.array([min(r[5],r[6])>=2 for r in rows]); 
        if m.sum()>3: summary(d[m],s[m],'  >=2 papers each side')
        for r,x in sorted(zip(rows,f),key=lambda z:-abs(z[0][12])): print(('F ' if x else '  ')+f"{r[0]:26s} T={r[2]:.0f} ({r[3]:.0f}-{r[4]:.0f}) n {r[5]}/{r[6]} logK {r[9]:+.2f} dH {r[10]:+.1f} d={r[12]:+.2f} s={r[13]:.2f} ends {r[14]:+.2f}/{r[15]:+.2f}")
