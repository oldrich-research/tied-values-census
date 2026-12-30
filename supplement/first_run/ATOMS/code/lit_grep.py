import re,glob
want="40Cl 84Br 88Nb 100Sn 102Sn 106Tc 106Rh 106In 110In 112Rh 113Sb 120In 120Ba 121Ba 122In 124In 126La 129In 131In 132In 132I 138Pm 139Cs 140Pm 140Eu 140Tb 142Eu 142Tb 143Gd 145Dy 149La 150Pm 150Ho 152Pm 152Tm 154Pr 154Pm 169Dy 168Ho 170Ho 171Ho 174Tm 176Tm 180Lu 186Ta 196Ir 97Rh 118Sb 116Sb 113Ag 101Tc 162Tm 156Ho".split()
for f in sorted(glob.glob('*.txt')):
    t=open(f,encoding='utf8',errors='replace').read(); hit=[]
    for w in want:
        A,El=re.match(r'(\d+)(\w+)',w).groups()
        n=len(re.findall(rf'\b{A}\s?m?{El}\b',t))+len(re.findall(rf'{El}[- ]?{A}\b',t))
        if n>=2: hit.append(f'{w}:{n}')
    if hit: print(f,hit)
