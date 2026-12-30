import sys; sys.path.insert(0,'code')
from lib import *
from scipy import stats
h=sys.argv[1]; rows=[r for r in pickle.load(open('data/s1_rows.pkl','rb')) if h=='AB' or half(r['name'])==h]
for r in rows: r['d']=np.log(r['dm']/r['dc']); r['ex']=np.log(r['mlo']/r['chi']); r['de']=np.log(r['mhi']/r['clo'])
d=np.array([r['d'] for r in rows]); s=mad(d); m=np.median(d)
print('n',len(d),'median %.4f se %.4f scatter %.4f'%(m,1.25*s/np.sqrt(len(d)),s),'left/right 16/84 pct',np.percentile(d,[2.5,16,84,97.5]).round(4))
print('beyond +3s:',np.sum(d>3*s),' beyond -3s:',np.sum(d<-3*s),' beyond +0.1:',np.sum(d>.1),' < -0.1:',np.sum(d<-.1))
def tag(r):
    f=r['formula']; t=[]
    if re.search(r'H2 ?O',f): t.append('H2O')
    elif re.search(r'OH',f): t.append('OH')
    else: t.append('anhydrous')
    if re.search(r'\bU|U[O2-9 (]|Th(?![a-z])',f): t.append('U/Th')
    if re.search(r'UO2|U4|U6|\(U',f): t.append('uranyl')
    if re.search(r'Pb',f): t.append('Pb')
    if not re.search(r'O',f): t.append('no oxygen')
    if re.search(r'Al.*Si.*O',f) and 'H2' in f: t.append('hydrous alumosilicate')
    if re.search(r'As',f): t.append('As')
    if re.search(r'Fe',f): t.append('Fe')
    if re.search(r'Cu',f): t.append('Cu')
    return t
G=collections.defaultdict(list)
for r in rows:
    for t in tag(r): G[t].append(r['d'])
for k,v in sorted(G.items(),key=lambda z:np.median(z[1])): print('  %-24s n=%4d median %+.4f se %.4f scatter %.4f  <-3s %.2f >3s %.2f'%(k,len(v),np.median(v),1.25*mad(v)/np.sqrt(len(v)),mad(v),np.mean(np.array(v)<-3*s),np.mean(np.array(v)>3*s)))
dc=np.array([r['dc'] for r in rows]); print('with density',stats.spearmanr(dc,d)); y=np.array([r['year'] or np.nan for r in rows],float); ok=np.isfinite(y); print('with year',stats.spearmanr(y[ok],d[ok]))
Z=np.array([(r['V'] or np.nan) for r in rows],float); ok=np.isfinite(Z); print('with cell volume',stats.spearmanr(Z[ok],d[ok]))
for lo,hi in((0,2.2),(2.2,2.8),(2.8,3.5),(3.5,4.5),(4.5,6),(6,25)): z=(dc>=lo)&(dc<hi); print('  D %.1f-%.1f n%4d median %+.4f se %.4f'%(lo,hi,z.sum(),np.median(d[z]),1.25*mad(d[z])/np.sqrt(z.sum())))
if len(sys.argv)>2:
    print('EXCESS (lowest weighed > highest counted)')
    for r in sorted(rows,key=lambda r:-r['ex'])[:int(sys.argv[2])]: print('%-22s ex %+.3f d %+.3f meas "%s" calc "%s" own %s | %s | %s'%(r['name'],r['ex'],r['d'],r['mraw'][:44],r['craw'][:26],'%.2f-%.2f'%r['own'] if r['own'][0] else '-',r['formula'][:60],r['year']))
    print('DEFICIT')
    for r in sorted(rows,key=lambda r:r['de'])[:int(sys.argv[2])//2]: print('%-22s de %+.3f meas "%s" calc "%s" own %s | %s | %s'%(r['name'],r['de'],r['mraw'][:44],r['craw'][:26],'%.2f-%.2f'%r['own'] if r['own'][0] else '-',r['formula'][:60],r['year']))
