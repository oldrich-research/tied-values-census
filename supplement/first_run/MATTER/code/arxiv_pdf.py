"""fetch arXiv PDFs one at a time, keep text only"""
import subprocess,sys,os,time
ids=[l.strip() for l in open(sys.argv[1]) if l.strip()]
for i in ids:
    f='raw/arx/'+i.replace('/','_')+'.txt'
    if os.path.exists(f): continue
    p='/tmp/a.%d.pdf'%os.getpid(); subprocess.run(['curl','-sL','-m','60','https://arxiv.org/pdf/'+i,'-o',p])
    r=subprocess.run(['pdftotext','-layout',p,f],capture_output=True)
    print(i,os.path.getsize(f) if os.path.exists(f) else 'FAIL',flush=True); time.sleep(1.2)
print('done',flush=True)
