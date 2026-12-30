import re,subprocess,time,os,html
els="H Li Na Be Mg Ca B Al Ga In Tl C Si Ge Sn Pb N P As Sb Bi O S Se Te F Cl Br I K Rb Cs Sr Ba Zn Cd Hg Cu Ag Au He Ne Ar Kr Xe Ti V Cr Mn Fe Co Ni Sc Y La Zr Hf Nb Ta W Re Os Ir Pt Pd Rh Ru Mo Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Th U D T".split()
def get(u,f):
    subprocess.run(['curl','-s','-L','-m','60','-o',f,u]); time.sleep(0.25)
ids={}
for e in els:
    f=f'wb/_s_{e}.html'
    if not os.path.exists(f): get(f'https://webbook.nist.gov/cgi/cbook.cgi?Formula={e}&AllowOther=on&AllowExtra=on&Units=SI&cDI=on',f)
    t=open(f,encoding='utf8',errors='replace').read()
    n=0
    for m in re.finditer(r'<li><a href="/cgi/cbook.cgi\?ID=([CBR]\d+)[^"]*">([^<]*)</a>\s*\(?([^\n]*)',t):
        ids[m.group(1)]=(html.unescape(m.group(2)),re.sub('<[^>]*>','',m.group(3))); n+=1
    if n==0:
        m=re.search(r'cbook.cgi\?ID=([CBR]\d+)&(?:amp;)?(?:Units=SI&(?:amp;)?)?Mask=1000',t)
        if m: ids[m.group(1)]=(e,'single')
    print(e,n,end='; ')
print(len(ids))
open('wb/ids.tsv','w').write('\n'.join(f'{k}\t{v[0]}\t{v[1]}' for k,v in ids.items()))
for k in ids:
    f=f'wb/{k}.html'
    if not os.path.exists(f): get(f'https://webbook.nist.gov/cgi/cbook.cgi?ID={k}&Units=SI&Mask=1000',f)
print('done')
