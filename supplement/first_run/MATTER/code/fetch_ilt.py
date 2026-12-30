"""ILThermo sets with plain curl, one at a time, ~2.5/s."""
import json,subprocess,os,time,gzip
L=[]
for k,mn in (('JYHK',1),('jBwV',25),('Qneg',2)):
    for r in json.load(open('raw/ilt/list1_%s.json'%k))['res']:
        if r[7] and int(r[7])>=mn and 'iquid' in (r[3] or ''): L.append(r[0])
for k in ('iQPY','Qneg'):
    for r in json.load(open('raw/ilt/list2_%s.json'%k))['res']: L.append(r[0])
L=list(dict.fromkeys(L)); print(len(L),flush=True); bad=0
for i,s in enumerate(L):
    f='raw/ilt/%s.json.gz'%s
    if os.path.exists(f): continue
    p=subprocess.run(['curl','-s','-m','40','https://ilthermo.boulder.nist.gov/ILT2/ilset?set='+s],capture_output=True)
    try: json.loads(p.stdout); open(f,'wb').write(gzip.compress(p.stdout)); bad=0
    except Exception as e:
        bad+=1; print('FAIL',s,p.stdout[:80],flush=True)
        if bad>5: print('stopping: host refuses',flush=True); break
        time.sleep(5)
    time.sleep(0.25)
    if i%300==0: print(i,time.strftime('%H:%M:%S'),flush=True)
print('done',flush=True)
