"""Async TAP client for the ESA Gaia archive. usage: atap.py out.csv[.gz] "ADQL" """
import sys,urllib.request,urllib.parse,time,re
B="https://gea.esac.esa.int/tap-server/tap/async"
def req(u,d=None,t=300,tries=6):
    for k in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request(u,data=d),timeout=t)
        except Exception as e:
            body=e.read()[:1500].decode(errors='ignore') if hasattr(e,'read') else ''
            m=re.search(r'Message: </b>(.*?)</li>',body,re.S)
            print('retry',k,e,(m.group(1) if m else body[:300]),file=sys.stderr,flush=True)
            if getattr(e,'code',0)==400 or k==tries-1: raise
            time.sleep(6*(k+1))
def atap(q,out,maxwait=3000):
    d=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',PHASE='RUN',QUERY=q)).encode()
    r=req(B,d); job=r.geturl()
    if not re.search(r'async/[\w\-]+$',job):
        m=re.search(r'jobId>(?:<!\[CDATA\[)?([\w\-]+)',r.read().decode(errors='ignore')); job=B+'/'+m.group(1)
    t0=time.time()
    while True:
        ph=req(job+'/phase').read().decode().strip()
        if ph in('COMPLETED','ERROR','ABORTED'): break
        if time.time()-t0>maxwait: print('timeout',job,ph); return None
        time.sleep(5)
    if ph!='COMPLETED':
        print(ph,req(job+'/error').read().decode(errors='ignore')[:1500]); return None
    b=req(job+'/results/result',t=1200).read(); open(out,'wb').write(b)
    print(out,len(b),'bytes',b.count(b'\n')-1 if b[:2]!=b'\x1f\x8b' else 'gz','rows',round(time.time()-t0),'s'); return out
if __name__=='__main__': atap(sys.argv[2],sys.argv[1])
