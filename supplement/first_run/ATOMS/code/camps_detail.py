import pickle,re,sys
ds=pickle.load(open('../work/ensdf.pkl','rb')); want=[a.split(':') for a in sys.argv[1:]]
for nuc,El,E1,E2 in want:
    El,E1,E2=float(El),float(E1),float(E2); print('=====',nuc,El,E1,E2)
    for d in ds:
        if d['nuc']!=nuc: continue
        for l in d['levels']:
            if l['E'] is None or abs(l['E']-El)>1.6: continue
            o=[]
            for g in l['g']:
                if g['E'] and min(abs(g['E']-E1),abs(g['E']-E2))<1.6: o.append(f"{g['Es']}±{g['dE']} I={g['RIs']}({g['dRIs']}) {g['M']} fl={g['flag']}{g['q']} "+' / '.join(t.strip() for _,_,t in g['com'])[:230])
            oth=[f"{g['Es']}:{g['RIs']}" for g in l['g'] if g['E'] and min(abs(g['E']-E1),abs(g['E']-E2))>=1.6]
            if o: print(f"[{d['id'][:44]} | {d['ref'][:20]} | {d['date']}] L={l['Es']}±{l['dE']} {l['J']} T={l['T']}"); [print('      ',x) for x in o]; print('       other:',oth[:8]) if oth else None
