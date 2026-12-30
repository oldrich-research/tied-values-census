"""R6: glacier mass, stakes against surveys (WGMS FoG 2026-02). look|sealed|all"""
import csv,sys,hashlib,datetime as dt,re,collections,pickle,os,numpy as np
mode=sys.argv[1] if len(sys.argv)>1 else 'look'
f=lambda x: float(x) if x not in('',None) else np.nan
D='raw/fog/data/'
MB=collections.defaultdict(dict); RM=collections.defaultdict(set); INV=collections.defaultdict(set); W=collections.defaultdict(dict)
for r in csv.DictReader(open(D+'mass_balance.csv')):
    a=f(r['annual_balance'])
    if np.isnan(a): continue
    MB[r['glacier_id']][int(r['year'])]=(a,f(r['annual_balance_unc']),f(r['area'])); RM[r['glacier_id']].add(r['remarks'] or '')
    if not np.isnan(f(r['winter_balance'])): W[r['glacier_id']][int(r['year'])]=f(r['winter_balance'])
GL={}
for r in csv.DictReader(open(D+'glacier.csv')):
    if r['id'] in MB: GL[r['id']]=(r['short_name'],f(r['latitude']),f(r['longitude']),r['country'],r['gtng_region'])
if not os.path.exists('data/change_mb.pkl'):
    C=[]
    for r in csv.DictReader(open(D+'change.csv')):
        if r['glacier_id'] in MB: C.append(r)
    pickle.dump(C,open('data/change_mb.pkl','wb'))
C=pickle.load(open('data/change_mb.pkl','rb'))
def dec(s): 
    d=dt.date.fromisoformat(s); return d.year+(d.timetuple().tm_yday-1)/365.25
out=[]
for r in C:
    g=r['glacier_id']; t0,t1=dec(r['begin_date']),dec(r['end_date']); T=t1-t0
    if T<4: continue
    dh=f(r['elevation_change']); eh=f(r['elevation_change_unc'])
    if np.isnan(dh): continue
    # balance years: year Y runs from Oct (Y-1) to Sep Y in the north, Apr to Mar in the south
    sh=GL[g][1]<0 if g in GL else False
    start=t0+(.25 if not sh else .75); y0=int(np.floor(start))+ (0 if (start%1)<.5 else 1); 
    end=t1+(.25 if not sh else .75); y1=int(np.floor(end))+(0 if (end%1)<.5 else 1)
    ys=range(y0+0,y1)  # balance years y with y-0.75 .. y+0.25 inside
    ys=[y for y in range(y0,y1+1) if (y-.75 if not sh else y-1.25+1)>=t0-.6 and (y+.25-.0 if not sh else y+.25)<=t1+.9]
    # simple: years whose end (Sep 30 Y) lies in (t0+0.5, t1+0.5]
    e_=.75 if not sh else .25
    ys=[y for y in range(1900,2027) if t0+.5<y+e_<=t1+.5]
    have=[y for y in ys if y in MB[g]]
    if len(ys)<4 or len(have)<.9*len(ys): continue
    b=np.array([MB[g][y][0] for y in have]); eb=np.array([MB[g][y][1] for y in have]); 
    gl=b.mean(); eg_r=np.nanmean(eb)/np.sqrt(len(b)) if np.isfinite(eb).any() else .3/np.sqrt(len(b)); miss=np.std(b)/np.sqrt(len(b))*np.sqrt(1-len(b)/len(ys)) if len(b)>1 else 0
    ge=dh*.85/T; egeo=np.hypot((eh if eh>0 else 1.)*.85/T,abs(dh)*.06/T)
    season=.35*np.hypot(1,1)/T    # one survey at another date than the stratigraphic year: about 0.35 m w.e. each
    err=np.hypot(np.hypot(eg_r,miss),np.hypot(egeo,season))
    hug='Hugonnet' in (r['investigators']+r['references'])
    cal=any(re.search('calibrat|homogen|geodetic|reanaly|adjust|correct',x,re.I) for x in RM[g])
    out.append(dict(g=g,name=GL[g][0],lat=GL[g][1],lon=GL[g][2],cc=GL[g][3],reg=GL[g][4],t0=t0,t1=t1,T=T,n=len(have),gl=gl,ge=ge,d=gl-ge,s=err,egeo=egeo,eg=eg_r,hug=hug,cal=cal,area=np.nanmedian([MB[g][y][2] for y in have]) if any(np.isfinite(MB[g][y][2]) for y in have) else f(r['area']),ref=r['references'],bp=r['begin_platform'],ep=r['end_platform'],w=np.mean([W[g][y] for y in have if y in W[g]]) if any(y in W[g] for y in have) else np.nan,nm=len(ys)-len(have)))
if mode!='all': out=[o for o in out if (hashlib.sha256(o['g'].encode()).digest()[0]<128)==(mode=='look')]
A={k:np.array([o[k] for o in out]) for k in out[0]}
def rs(x): return 1.4826*np.median(abs(x-np.median(x)))
def best(sel):
    """one row per glacier: longest interval"""
    keep=[]; 
    for g in sorted(set(A['g'][sel])):
        k=np.where(sel&(A['g']==g))[0]; keep.append(k[np.argmax(A['T'][k])])
    return np.array(keep,int)
def rep(k,l):
    if len(k)<6: return
    d,s=A['d'][k],A['s'][k]; p=d/s; print(f"{l:34s} N {len(k):4d} med d {np.median(d):7.3f}±{1.25*rs(d)/np.sqrt(len(k)):.3f} mean {d.mean():7.3f} rsd {rs(d):.3f} med s {np.median(s):.3f} med p {np.median(p):5.2f} f {rs(p):.2f} >2,3,5 {np.mean(abs(p)>2):.2f} {np.mean(abs(p)>3):.2f} {np.mean(abs(p)>5):.2f}")
if __name__=='__main__':
    print(mode,'glaciers with balances',len(MB),'pairs',len(out),'glaciers',len(set(A['g'])))
    rep(np.arange(len(out)),'all pairs'); H=best(A['hug']); O=best(~A['hug']); rep(H,'satellite (Hugonnet), longest'); rep(O,'other surveys, longest')
    B=best(np.ones(len(out),bool)); rep(B,'longest per glacier'); rep(best(~A['cal']),'  no remark of calibration'); rep(best(A['cal']),'  remark: calibrated etc.')
    for lab,v,bb in(('lat',abs(A['lat']),(0,30,45,55,65,75,90)),('area km2',A['area']/1e6,(0,.5,2,5,20,1e4)),('T',A['T'],(4,9,15,25,80)),('mid epoch',(A['t0']+A['t1'])/2,(1900,1975,1990,2000,2010,2030)),('winter bal',A['w'],(0,.8,1.4,2,9)),('geod',A['ge'],(-5,-1,-.6,-.3,0,3)),('n',A['n'],(4,6,10,20,80))):
        for lo,hi in zip(bb[:-1],bb[1:]): rep(np.intersect1d(B,np.where((v>=lo)&(v<hi))[0]),f'{lab} {lo}..{hi}')
    for reg in sorted(set(A['reg'])): rep(np.intersect1d(B,np.where(A['reg']==reg)[0]),str(reg))
    # split by winter balance
    dry=np.intersect1d(B,np.where(A['w']<.8)[0]); wet=np.intersect1d(B,np.where(A['w']>=.8)[0]); print(); rep(dry,'DRY'); rep(wet,'WET')
    rep(np.intersect1d(dry,np.where(~A['hug'])[0]),'dry, other surveys'); rep(np.intersect1d(dry,np.where(A['hug'])[0]),'dry, Hugonnet'); rep(np.intersect1d(dry,np.where(~A['cal'])[0]),'dry, no calibration remark')
    Hd=np.intersect1d(H,np.where(A['w']<.8)[0]); Hw=np.intersect1d(H,np.where(A['w']>=.8)[0]); rep(Hd,'dry, satellite pair only'); rep(Hw,'wet, satellite pair only')
    if mode=='all':
        for j in sorted(dry,key=lambda j:A['d'][j]): print('  ',A['name'][j],A['cc'][j],'%.1f'%A['lat'][j],'w %.2f'%A['w'][j],'%.0f-%.0f n%d'%(A['t0'][j],A['t1'][j],A['n'][j]),'stakes %.2f survey %.2f d %.2f ± %.2f'%(A['gl'][j],A['ge'][j],A['d'][j],A['s'][j]),'area %.1f'%(A['area'][j]/1e6),'CAL' if A['cal'][j] else '',A['ref'][j][:50])
        f0=max(1,rs(A['d'][B]/A['s'][B])); print('FAILURES')
        for j in sorted(B,key=lambda j:-abs(A['d'][j]/A['s'][j])):
            q=(A['d'][j]-np.median(A['d'][B]))/A['s'][j]/f0
            if abs(q)>3: print('  ',A['name'][j],A['cc'][j],A['g'][j],'w %.2f'%A['w'][j],'%.1f-%.1f n%d miss%d'%(A['t0'][j],A['t1'][j],A['n'][j],A['nm'][j]),'stakes %.2f±%.2f survey %.2f±%.2f d %.2f pull %.1f'%(A['gl'][j],A['eg'][j],A['ge'][j],A['egeo'][j],A['d'][j],q),'area %.1f'%(A['area'][j]/1e6),'CAL' if A['cal'][j] else '',A['ref'][j][:70])
        with open('data/r6_glaciers.tsv','w') as fo:
            fo.write('glacier_id\tname\tcountry\tlat\tlon\tarea_km2\tt0\tt1\tn_years\tstakes_mwe_yr\tsurvey_mwe_yr\tdiff\terr\twinter_balance\tcalibration_remark\tsurvey_reference\n')
            for j in B: fo.write('\t'.join(map(str,(A['g'][j],A['name'][j],A['cc'][j],A['lat'][j],A['lon'][j],round(A['area'][j]/1e6,2),round(A['t0'][j],2),round(A['t1'][j],2),A['n'][j],round(A['gl'][j],3),round(A['ge'][j],3),round(A['d'][j],3),round(A['s'][j],3),round(A['w'][j],2),A['cal'][j],A['ref'][j][:120].replace('\t',' '))))+'\n')
