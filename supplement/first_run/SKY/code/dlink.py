"""DataLink fetch: dlink.py out TYPE id[,id...]"""
import sys,urllib.request,urllib.parse,gzip,time,re
def get(ids,typ,out,tries=4,fmt='csv'):
    for t in range(tries):
        d=urllib.parse.urlencode(dict(ID=ids,RETRIEVAL_TYPE=typ,RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT=fmt,USE_ZIP_ALWAYS='false')).encode()
        try:
            r=urllib.request.urlopen(urllib.request.Request('https://gea.esac.esa.int/data-server/data',data=d),timeout=600); x=r.read()
            if x[:2]==b'\x1f\x8b': x=gzip.decompress(x)
            open(out,'wb').write(x); print(typ,len(x),x[:200] if x[:2]!=b'PK' else 'zip'); return x
        except Exception as e:
            b=e.read().decode(errors='ignore') if hasattr(e,'read') else ''; print(typ,'retry',t,e,re.sub(r'\s+',' ',re.sub('<[^>]+>',' ',b))[-600:]); 
            if '500' in str(e) or '400' in str(e): return None
            time.sleep(10)
if __name__=='__main__': get(sys.argv[3],sys.argv[2],sys.argv[1])
