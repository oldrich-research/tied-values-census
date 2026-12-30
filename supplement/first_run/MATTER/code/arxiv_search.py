"""arXiv API: candidate papers for M1 (Curie-Weiss temperature + saturation field + ordering temperature)."""
import subprocess,re,time,json,urllib.parse
Q=['abs:"saturation field" AND abs:antiferromagnet AND abs:Eu','abs:"saturation field" AND abs:antiferromagnet AND abs:Gd','abs:"saturation field" AND abs:antiferromagnet AND abs:Mn','abs:"saturation field" AND abs:antiferromagnet AND abs:Cu','abs:"saturation field" AND abs:antiferromagnet AND abs:Yb',
'abs:"saturation field" AND abs:"triangular lattice" AND abs:antiferromagnet','abs:"Curie-Weiss" AND abs:"saturation" AND abs:antiferromagnet AND abs:"high-field"','abs:EuT AND abs:antiferromagnetic','abs:"Eu2+" AND abs:antiferromagnetic AND abs:"single crystals"','abs:Eu AND abs:"antiferromagnetic order" AND abs:"molecular field theory"',
'abs:Eu AND abs:"antiferromagnetic" AND abs:"magnetization" AND abs:"spins-7/2"','abs:Eu AND abs:"helical" AND abs:"antiferromagnetic" AND abs:"saturation"','abs:Gd AND abs:"antiferromagnetic" AND abs:"single crystal" AND abs:"metamagnetic"','abs:"quasi-two-dimensional" AND abs:antiferromagnet AND abs:"critical field" AND abs:pyrazine',
'abs:"high-field magnetization" AND abs:antiferromagnet AND abs:"spin-5/2"','abs:"high-field magnetization" AND abs:antiferromagnet AND abs:"exchange"','abs:"Mn2+" AND abs:antiferromagnet AND abs:"spin-flop" AND abs:"saturation"','abs:"Fe3+" AND abs:antiferromagnet AND abs:"high-field"','abs:"square lattice" AND abs:antiferromagnet AND abs:"saturation field"','abs:"spin chain" AND abs:"saturation field" AND abs:susceptibility',
'abs:Eu AND abs:antiferromagnet AND abs:"topological" AND abs:"magnetization"','abs:EuCd2 OR abs:EuIn2As2 OR abs:EuSn2As2 OR abs:EuMg2Bi2 OR abs:EuZn2','abs:"fully polarized" AND abs:antiferromagnet AND abs:"Curie-Weiss"']
S={}
for q in Q:
    u='https://export.arxiv.org/api/query?search_query=%s&start=0&max_results=100&sortBy=relevance'%urllib.parse.quote(q)
    t=subprocess.run(['curl','-s','-m','60',u],capture_output=True,text=True).stdout
    n=0
    for e in re.findall(r'<entry>(.*?)</entry>',t,re.S):
        i=re.search(r'<id>.*?abs/(.*?)</id>',e).group(1); ti=re.sub(r'\s+',' ',re.search(r'<title>(.*?)</title>',e,re.S).group(1)); ab=re.sub(r'\s+',' ',re.search(r'<summary>(.*?)</summary>',e,re.S).group(1))
        i=re.sub(r'v\d+$','',i); S.setdefault(i,(ti,ab,[]))[2].append(q); n+=1
    print(n,q,flush=True); time.sleep(3.2)
json.dump(S,open('raw/arx/list.json','w')); print(len(S))
