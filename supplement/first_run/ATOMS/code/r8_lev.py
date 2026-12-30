import pickle,sys
ds=pickle.load(open('../work/ensdf.pkl','rb'))
for a in sys.argv[1:]:
    n,e=a.split(':');e=float(e);print('==',n,e)
    for d in ds:
        if d['nuc']!=n: continue
        for l in d['levels']:
            if l['E'] is not None and abs(l['E']-e)<1.5 and l['T']: print('  ',d['id'][:48],'|',l['Es'],l['J'],'T=',l['T'],l['dT'],'|',' '.join(t.strip() for _,_,t in l['com'])[:230],'|',d['date'])
