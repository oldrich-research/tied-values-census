import subprocess,re,time,json,os,urllib.parse
Q=['abs:antiferromagnetic AND abs:Eu AND abs:magnetization','abs:antiferromagnet AND abs:Eu AND abs:susceptibility','abs:antiferromagnetic AND abs:Gd AND abs:magnetization','abs:antiferromagnetic AND abs:europium','abs:antiferromagnetic AND abs:gadolinium',
'abs:antiferromagnet AND abs:"saturation field"','abs:antiferromagnetic AND abs:"saturation field"','abs:"saturation magnetization" AND abs:antiferromagnet AND abs:"Curie-Weiss"','abs:antiferromagnet AND abs:Mn AND abs:"spin-5/2"','abs:antiferromagnet AND abs:Mn AND abs:"high-field"','abs:antiferromagnet AND abs:Fe AND abs:"spin-5/2"','abs:antiferromagnet AND abs:"triangular lattice" AND abs:"magnetization plateau"',
'abs:antiferromagnet AND abs:Cu AND abs:"critical field" AND abs:"two-dimensional"','abs:antiferromagnet AND abs:Yb AND abs:"triangular lattice"','abs:"molecular field theory" AND abs:antiferromagnet AND abs:Eu','abs:"honeycomb" AND abs:antiferromagnet AND abs:"high-field"','abs:"pulsed magnetic fields" AND abs:antiferromagnet AND abs:saturation','abs:"spin chain" AND abs:"saturation field"']
F='raw/arx/list2.json'; S=json.load(open(F)) if os.path.exists(F) else {}
done=set(json.load(open('raw/arx/done.json'))) if os.path.exists('raw/arx/done.json') else set()
for q in Q:
    if q in done: continue
    u='https://export.arxiv.org/api/query?search_query=%s&start=0&max_results=200&sortBy=relevance'%urllib.parse.quote(q)
    t=subprocess.run(['curl','-s','-m','90',u],capture_output=True,text=True).stdout; n=0
    for e in re.findall(r'<entry>(.*?)</entry>',t,re.S):
        i=re.search(r'<id>.*?abs/(.*?)</id>',e).group(1); ti=re.sub(r'\s+',' ',re.search(r'<title>(.*?)</title>',e,re.S).group(1)); ab=re.sub(r'\s+',' ',re.search(r'<summary>(.*?)</summary>',e,re.S).group(1))
        i=re.sub(r'v\d+$','',i); S.setdefault(i,[ti,ab]); n+=1
    print(n,len(S),q,flush=True)
    if n: done.add(q)
    json.dump(S,open(F,'w')); json.dump(sorted(done),open('raw/arx/done.json','w')); time.sleep(3.2)
print('done',flush=True)
