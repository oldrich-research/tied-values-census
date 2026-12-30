import re,sys,os,glob
sys.path.insert(0,'code'); from m1_extract import clean,S
W=re.compile(r'(?:Curie[- ]Weiss temperature|Weiss temperature|Weiss constant|Curie temperature|θ|Θ|ϑ)(?!D|R|E)[^.;]{0,70}?[-+]?\d+\.?\d*\s?(?:\(\d+\))?\s?K\b')
H=re.compile(r'(?:saturat\w*|fully[- ]polari[sz]ed|polari[sz]ation|critical field\w*|Hsat|Hc|Bc|Hs)[^;]{0,110}?\d+\.?\d*\s?(?:\(\d+\))?\s?(?:T\b|kOe|Tesla|tesla)')
N=re.compile(r'(?:TN\w*|N[ée]el temperature|order\w* (?:at|below))[^.;]{0,40}?\d+\.?\d*\s?(?:\(\d+\))?\s?K\b')
F=re.compile(r'(?:Curie|fit)[^.]{0,120}?(?:above|between|range|from|≥|>)\s?[^.]{0,25}?\d+\s?K')
def show(i,skip=0):
    f='raw/arx/t/'+i.replace('/','_')+'.txt'
    t=clean(open(f,encoding='utf-8',errors='replace').read()); t=re.split(r'\b(?:REFERENCES|References)\b',t)[0] if len(re.split(r'\b(?:REFERENCES|References)\b',t)[0])>5000 else t
    out=[]
    for lab,rx,k,a,b in (('W',W,4,20,40),('H',H,5,60,30),('N',N,2,5,15),('F',F,1,0,5)):
        seen=set();n=0
        for m in rx.finditer(t):
            s=t[max(0,m.start()-a):m.end()+b]; key_=re.sub(r'\D','',m.group())[:8]
            if key_ in seen: continue
            seen.add(key_); out.append('  %s %s'%(lab,s)); n+=1
            if n>=k: break
    if any(o.startswith('  W') for o in out) and any(o.startswith('  H') for o in out):
        ti=S.get(i,[t[:90]])[0][:100]; print('### %s %s'%(i,ti)); print('\n'.join(o[:260] for o in out))
        return 1
if __name__=='__main__':
    L=[x[:-4].replace('cond-mat_','cond-mat/') for x in sorted(os.listdir('raw/arx/t'))]
    done=set(open('/tmp/read.txt').read().split()) if os.path.exists('/tmp/read.txt') else set()
    for i in L:
        if i in done: continue
        show(i)
