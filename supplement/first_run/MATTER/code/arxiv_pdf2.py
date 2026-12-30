"""re-fetch with reading-order text (two columns separated); 3 workers"""
import subprocess,sys,os,time
from concurrent.futures import ThreadPoolExecutor
ids=[]
for f in sys.argv[1:]: ids+=[l.strip() for l in open(f) if l.strip()]
ids=list(dict.fromkeys(ids))
def g(i):
    f='raw/arx/t/'+i.replace('/','_')+'.txt'
    if os.path.exists(f) and os.path.getsize(f)>2000: return
    p='/tmp/p.%s.pdf'%i.replace('/','_'); subprocess.run(['curl','-sL','-m','80','https://arxiv.org/pdf/'+i,'-o',p]); subprocess.run(['pdftotext',p,f],capture_output=True)
    if os.path.exists(p): os.remove(p)
    time.sleep(1)
with ThreadPoolExecutor(3) as p: list(p.map(g,ids))
print('done')
