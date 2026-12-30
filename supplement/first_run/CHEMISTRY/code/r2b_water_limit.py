"""R2b: Gibbs-Duhem/continuity at the water end. The excess heat capacity must vanish at x -> 0 at every temperature: growth of CpE between two temperatures at the most dilute
composition, divided by x, is the change of the partial molar excess heat capacity of the solute. All aqueous binaries with Cp at x_solute <= 0.25 over >= 30 K."""
from r2_cpe import *
W='XLYOFNOQVPJJNP-UHFFFAOYSA-N'
aut=lambda d:(CIT[d][1] or '?').split(',')[0]+str(CIT[d][3])
def cpw(T): # liquid water at 0.1 MPa, J/K/mol (IAPWS-95 values 298..363 K, quadratic)
    t=np.array([283.15,293.15,303.15,313.15,323.15,333.15,343.15,353.15,363.15]); c=np.array([75.52,75.38,75.30,75.29,75.32,75.40,75.49,75.61,75.78]); return float(np.interp(T,t,c))
D=collections.defaultdict(dict)
for (key,doi,T,ex),v in C.items():
    if W not in key or ex: continue
    k=key[0] if key[1]==W else key[1]
    for x,y,m,u in v:
        xs=x if key[0]==k else 1-x
        if .02<=xs<=.25: D[(k,doi,round(xs,3))][T]=y
rows=[]
for (k,doi,xs),v in D.items():
    Ts=sorted(v)
    if Ts[-1]-Ts[0]<29 or Ts[0]<280: continue
    if xs!=min(x for (a,b,x) in D if a==k and b==doi and max(D[(a,b,x)])-min(D[(a,b,x)])>=29): continue
    a=np.array([(T,v[T]) for T in Ts]); p1=[pure(k,T,doi)[0] for T in (Ts[0],Ts[-1])]
    if None in p1: continue  # no measured pure solute at both temperatures
    dp=p1[1]-p1[0]
    grow=(a[-1,1]-a[0,1])-(1-xs)*(cpw(Ts[-1])-cpw(Ts[0]))-xs*dp
    M=molmass(CMP[k][1]); mm=(xs*M+(1-xs)*18.015)/1000 if M else None
    rows.append([k,CMP[k][0],half(doi),doi,aut(doi),xs,Ts[0],Ts[-1],a[0,1],a[-1,1],float(grow),float(grow/xs/(Ts[-1]-Ts[0])*50),a[-1,1]/mm/1000 if mm else None])
rows.sort(key=lambda r:-r[10]); tsv('R2b_water_limit.tsv','key solute half doi lab x T1 T2 Cp1 Cp2 growth_CpE growth_partial_per50K cp_mass_T2'.split(),rows,'growth_CpE in J/K/mol of solution between T1 and T2; cp_mass in J/g/K (water 4.18-4.20)')
if __name__=='__main__':
    print(len(rows)); g=np.array([r[10] for r in rows]); print('median growth',np.median(g),'S',mad(g))
    for r in rows: print(f"{r[4]:18s} {r[1][:42]:42s} x={r[5]} {r[6]:.0f}-{r[7]:.0f} Cp {r[8]:.1f}->{r[9]:.1f} growth {r[10]:+.1f} partial/50K {r[11]:+.0f} cp {r[12] if r[12] is None else round(r[12],2)} J/g/K")
