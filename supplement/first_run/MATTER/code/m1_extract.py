"""Print the sentences that carry Theta, T_N, H_sat, fit range for each paper (for reading by eye)."""
import re,json,sys,os,glob
S={}
for f in ('raw/arx/list.json','raw/arx/list2.json'):
    if os.path.exists(f): S.update({k:v[:2] for k,v in json.load(open(f)).items()})
def clean(t):
    t=t.replace('ﬁ','fi').replace('ﬂ','fl').replace('−','-').replace('–','-').replace('\x0c',' ')
    t=re.sub(r'-\n\s*','',t); return re.sub(r'\s+',' ',t)
WE=re.compile(r'(Curie[- ]Weiss|Weiss (?:temperature|constant)|paramagnetic Curie temperature|θ|Θ|ϑ)[^.]{0,200}?-?\d+\.?\d*\s?(?:\(\d+\))?\s?K')
HS=re.compile(r'(saturat|fully[- ]polari[sz]ed|critical field|polariz)[^.]{0,220}?\d+\.?\d*\s?(?:\(\d+\))?\s?(?:T\b|kOe|Tesla|tesla|Oe\b)')
FR=re.compile(r'(?:fit|range|above|between|from)[^.]{0,60}?\d+\s?K?\s?(?:-|to|≤|<|and)\s?[^.]{0,12}\d+\s?K')
def show(i,mx=4,w=230):
    f='raw/arx/t/'+i.replace('/','_')+'.txt'
    if not os.path.exists(f): return False
    t=clean(open(f,encoding='utf-8',errors='replace').read()); a=[m.start() for m in WE.finditer(t)]; b=[m.start() for m in HS.finditer(t)]
    if not a or not b: return False
    print('\n### %s %s'%(i,S.get(i,['?'])[0][:120]))
    for lab,p in (('W',a),('H',b)):
        last=-999;n=0
        for s in p:
            if s-last<w: continue
            print(' ',lab,t[max(0,s-50):s+w]); last=s; n+=1
            if n>=mx: break
    return True
if __name__=='__main__':
    for i in sys.argv[1:]: show(i)
