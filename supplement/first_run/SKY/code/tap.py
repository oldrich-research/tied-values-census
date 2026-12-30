import sys,urllib.request,urllib.parse,time
def tap(q,out=None,fmt='csv',tries=3,url="https://gea.esac.esa.int/tap-server/tap/sync"):
    d=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT=fmt,QUERY=q)).encode()
    for k in range(tries):
        try:
            r=urllib.request.urlopen(urllib.request.Request(url,data=d),timeout=300).read()
            break
        except urllib.error.HTTPError as e:
            r=e.read(); print('HTTP',e.code,r[:1500].decode(errors='ignore'),file=sys.stderr)
            if k==tries-1: raise
            time.sleep(3)
        except Exception as e:
            print(e,file=sys.stderr); 
            if k==tries-1: raise
            time.sleep(5)
    if out: open(out,'wb').write(r)
    return r.decode()
if __name__=='__main__':
    s=tap(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else None)
    print(s[:6000] if len(sys.argv)<=2 else len(s))
