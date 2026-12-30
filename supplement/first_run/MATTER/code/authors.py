import json,glob,pickle
from multiprocessing import Pool
def f(p):
    d=json.load(open(p)); c=d['Citation']; a=c.get('sAuthor') or []
    a=a if isinstance(a,list) else [a]
    return c.get('sDOI') or p[8:-5],[x for x in a],c.get('sTitle'),c.get('sPubName'),c.get('yrPubYr')
if __name__=='__main__':
    with Pool(12) as p: r=p.map(f,glob.glob('raw/tml/**/*.json',recursive=True),chunksize=50)
    pickle.dump({x[0]:x[1:] for x in r},open('data/authors.pkl','wb')); print(len(r))
