"""R11: asteroid masses, moon or spacecraft against pull on other bodies (SsODNet, all measurements)"""
import json,glob,re,numpy as np,collections
O={}
for fn in glob.glob('raw/ast/*.json'):
    n=fn.split('/')[-1][:-5]
    for q in json.load(open(fn)).get('data',[]):
        for x in q['datacloud'].get('masses',[]):
            if x['name'] not in(n,'134340'): continue
            try: m=float(x['mass']); eu=abs(float(x['err_mass_up'])); ed=abs(float(x['err_mass_down']))
            except Exception: continue
            y=re.search(r'(\d{4})',x['bibref'] or x['shortbib']); O.setdefault(n,{})[(x['method'],x['shortbib'],m)]=(m,(eu+ed)/2,x['method'],int(y.group(1)) if y else 0,x['shortbib'])
B=lambda t: t.startswith('Bin') or t=='SPACE'
def wmed(v,e):
    o=np.argsort(v); w=1/np.array(e)[o]**2; c=np.cumsum(w)/w.sum(); return np.array(v)[o][np.searchsorted(c,.5)]
rows=[]; print('asteroid        moon/spacecraft (1e18 kg)            pull: N  weighted median   ratio   pull(sigma)')
for n,d in sorted(O.items(),key=lambda x:-max(v[0] for v in x[1].values())):
    b=[v for v in d.values() if B(v[2]) and v[1]>0]; p=[v for v in d.values() if not B(v[2]) and v[1]>0]
    if not b or not p: continue
    mb=wmed([v[0] for v in b],[max(v[1],.01*v[0]) for v in b]); eb=max(min(max(v[1],.01*v[0]) for v in b),1.25*1.48*np.median([abs(v[0]-mb) for v in b])/np.sqrt(len(b)))
    mp=wmed([v[0] for v in p],[v[1] for v in p]); ep=max(min(v[1] for v in p),1.25*1.48*np.median([abs(v[0]-mp) for v in p])/np.sqrt(len(p)))
    print(f"{n:12s} {mb/1e18:9.3f} ± {eb/1e18:7.3f} ({','.join(sorted({v[2] for v in b}))}, {len(b)})   {len(p):3d} {mp/1e18:9.3f} ± {ep/1e18:7.3f}  ratio {mp/mb:5.2f}  {(mp-mb)/np.hypot(eb,ep):5.1f}")
    for v in p: rows.append((n,mb,eb,v[0],v[1],v[2],v[3],v[4]))
A=np.array([(r[1],r[2],r[3],r[4],r[6],r[5]=='EPHEM') for r in rows]); d=np.log(A[:,2]/A[:,0]); s=np.hypot(A[:,1]/A[:,0],A[:,3]/A[:,2]); q=(A[:,2]-A[:,0])/np.hypot(A[:,1],A[:,3])
rs=lambda x:1.4826*np.median(abs(x-np.median(x)))
def rep(m,l):
    if m.sum()>4: print(f"{l:26s} N {m.sum():4d} objects {len({rows[i][0] for i in np.where(m)[0]}):2d} median ratio {np.exp(np.median(d[m])):5.2f} rsd(ln) {rs(d[m]):.2f} med pull {np.median(q[m]):5.2f} f {rs(q[m]):.2f} >2,3,5: {np.mean(abs(q[m])>2):.2f} {np.mean(abs(q[m])>3):.2f} {np.mean(abs(q[m])>5):.2f} too heavy {np.mean(d[m]>0):.2f}")
a1=np.ones(len(d),bool); rep(a1,'all'); rep(A[:,5]==0,'DEFLECT'); rep(A[:,5]==1,'EPHEM')
for lo,hi in((0,1.5e18),(1.5e18,4e18),(4e18,1e19),(1e19,1e20),(1e20,1e22)): rep((A[:,0]>=lo)&(A[:,0]<hi),f'true mass {lo:.0e}-{hi:.0e}')
for lo,hi in((1900,2005),(2005,2012),(2012,2018),(2018,2030)): rep((A[:,4]>=lo)&(A[:,4]<hi),f'year {lo}-{hi}')
sn=A[:,2]/A[:,3]
for lo,hi in((0,3),(3,6),(6,15),(15,1e9)): rep((sn>=lo)&(sn<hi),f'printed S/N {lo}-{hi}')
rep((sn>=6)&(A[:,0]<1.2e19),'S/N>6 and small mass')
with open('data/r11_asteroids.tsv','w') as f:
    f.write('asteroid\tM_moon_kg\terr\tM_pull_kg\terr\tmethod\tyear\treference\n'); [f.write('\t'.join(map(str,r))+'\n') for r in rows]
