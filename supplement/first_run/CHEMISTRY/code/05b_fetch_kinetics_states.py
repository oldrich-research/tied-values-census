"""Where a search returned an index of electronic states, follow the entry with most records (ground state)."""
import re,glob,subprocess,time,html
for f in glob.glob('raw/kin/*.html'):
    s=open(f,errors='ignore').read()
    if 'records matched' not in s and 'record matched' not in s or 'name="data' in s: continue
    best=None
    for tr in re.findall(r'<tr[^>]*>(.*?)</tr>',s,re.S):
        m=re.search(r'(\d+)\s+records? matched',re.sub('<[^>]+>','',tr)); h=re.search(r'href="([^"]*ReactionSearch[^"]*)"',tr)
        if m and h and (best is None or int(m.group(1))>best[0]): best=(int(m.group(1)),html.unescape(h.group(1)))
    if not best: continue
    u=best[1]; u=re.sub(r';jsessionid=[^?]*','',u); u='https://kinetics.nist.gov'+(u if u.startswith('/') else '/kinetics/'+u)
    r=subprocess.run(['curl','-s','-f','-m','90',u],capture_output=True)
    if b'name="data' in r.stdout: open(f,'wb').write(r.stdout); print('ok',f,best[0])
    else: print('??',f,u,len(r.stdout))
    time.sleep(1)
