import pickle,re
AU=pickle.load(open('MATTER/data/authors.pkl','rb'))
def labname(doi):
    a=AU.get(doi,([''],))[0]; s=a[-1] if a else ''
    return re.sub(r'\s*\[.*','',s).strip()
def canon(l):
    m=re.match(r'([^,]+),\s*(\w)',l); return (m.group(1)+' '+m.group(2)) if m else l
