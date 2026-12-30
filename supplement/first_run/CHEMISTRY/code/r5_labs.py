"""How well do laboratories agree on the heat of fusion of one ionic crystal? (ILThermo, all Crystal->Liquid records)"""
from lib import *
import glob
def load():
    L=collections.defaultdict(list)
    for f in glob.glob(RAW+'/ilf/*.json'):
        x=json.load(open(f)); 
        if 'Enthalpy of transition' not in x['title']: continue
        L[x['_name']].append((x['_ref'],x['ref']['full'],x.get('expmeth'),x.get('phases'),x['data'],os.path.basename(f)[:-5]))
    return L
idx={r[0]:r for r in json.load(open(RAW+'/il1.json'))['res']}
def heats():
    H=collections.defaultdict(list)
    for n,v in load().items():
        for ref,full,m,ph,data,s in v:
            p=idx[s][3].split(';'); 
            if 'Liquid' in p and any('rystal' in q and 'liquid' not in q.lower().replace('liquid;','') for q in p if q!='Liquid'):
                meta=any('Metast' in q for q in p)
                try: h=float(data[0][-1][0]); u=float(data[0][-1][1])
                except Exception: continue
                H[n].append((ref,full,h,u,m,meta,p))
    return H
W=re.compile(r'Domansk|Krolikowsk|Paduszynsk|Zawadzk|Marciniak|Letcher|Pobudkowsk|Bogel|Lukoshko|Wlazlo|Skonieczny',re.I)
if __name__=='__main__':
    H=heats(); print(len(H),'salts',sum(map(len,H.values())))
    pr=[];rows=[]
    for n,v in H.items():
        labs=collections.defaultdict(list)
        for ref,full,h,u,m,meta,p in v:
            if meta: continue
            labs['Warsaw' if W.search(ref) or W.search(full) else ref.split(' et')[0].split(' and')[0].split(' (')[0]].append((h,m,ref))
        rows.append([n,len(labs),'; '.join(f"{a}: "+','.join(f'{h:g} [{m}]' for h,m,r in b) for a,b in labs.items())])
        if len(labs)<2: continue
        med={a:float(np.median([h for h,m,r in b])) for a,b in labs.items()}; ks=sorted(med)
        for i in range(len(ks)):
            for j in range(i): pr.append((abs(np.log(med[ks[i]]/med[ks[j]])),n,ks[i],med[ks[i]],ks[j],med[ks[j]]))
    tsv('IL_fusion_labs.tsv',['salt','n_labs','values_kJ_mol'],sorted(rows,key=lambda r:-r[1]))
    a=np.array([p[0] for p in pr]); w=np.array(['Warsaw' in (p[2],p[4]) for p in pr])
    for lab,m in (('all pairs',a>-1),('Warsaw vs others',w),('others vs others',~w)): print(lab,m.sum(),'median |ln ratio| %.3f'%np.median(a[m]),'share >0.35 %.2f'%np.mean(a[m]>.35),'>0.1 %.2f'%np.mean(a[m]>.1))
    for p in sorted(pr,reverse=True)[:45]: print(f'{p[0]:.2f} {p[1][:62]:62s} {p[2]} {p[3]} | {p[4]} {p[5]}')
