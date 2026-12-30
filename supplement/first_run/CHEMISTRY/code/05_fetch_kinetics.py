"""NIST Chemical Kinetics Database: both directions of a list of bimolecular reactions, one query after another."""
import subprocess,os,time,urllib.parse
L="""H+CH4=CH3+H2 OH+H2=H2O+H O+H2=OH+H H+O2=OH+O OH+CH4=CH3+H2O O+CH4=OH+CH3 OH+OH=H2O+O H+HO2=H2+O2 H+HO2=OH+OH O+HO2=OH+O2 OH+HO2=H2O+O2 H+H2O2=H2+HO2 OH+H2O2=H2O+HO2 OH+CO=CO2+H
H+C2H6=C2H5+H2 OH+C2H6=H2O+C2H5 CH3+C2H6=CH4+C2H5 H+C2H4=C2H3+H2 H+CH2O=HCO+H2 CH3+CH2O=CH4+HCO H+NH3=NH2+H2 OH+NH3=NH2+H2O O+NH3=NH2+OH NH2+CH4=CH3+NH3 H+HCl=Cl+H2 O+HCl=OH+Cl OH+HCl=H2O+Cl
CH3+HCl=CH4+Cl C2H5+HCl=C2H6+Cl H+HBr=H2+Br O+HBr=OH+Br OH+HBr=H2O+Br CH3+HBr=CH4+Br C2H5+HBr=C2H6+Br CH3+HI=CH4+I C2H5+HI=C2H6+I H+HI=H2+I H+Cl2=HCl+Cl H+Br2=HBr+Br H+I2=HI+I CH3+Cl2=CH3Cl+Cl
CH3+Br2=CH3Br+Br CH3+I2=CH3I+I Cl+Br2=BrCl+Br N+O2=NO+O N+NO=N2+O H+N2O=N2+OH N+OH=NO+H HO2+NO=OH+NO2 H+NO2=OH+NO ClO+NO=Cl+NO2 O+Cl2=ClO+Cl O+ClO=Cl+O2 CN+H2=HCN+H CN+H2O=HCN+OH CN+CH4=HCN+CH3
H+H2S=SH+H2 S+H2=SH+H S+O2=SO+O SO+O2=SO2+O SO+OH=SO2+H O+H2S=OH+SH OH+H2S=H2O+SH Cl+H2S=HCl+SH F+H2=HF+H F+H2O=HF+OH F+HCl=HF+Cl CF3+H2=CHF3+H CF3+CH4=CHF3+CH3 OH+CHF3=H2O+CF3 Cl+CHF3=HCl+CF3 Br+CHF3=HBr+CF3
CF3+C2H6=CHF3+C2H5 Cl+CH3Cl=HCl+CH2Cl Br+CH3Cl=HBr+CH2Cl Cl+CHCl3=HCl+CCl3 Br+CHCl3=HBr+CCl3 CCl3+Cl2=CCl4+Cl CCl3+Br2=CBrCl3+Br H+CCl4=HCl+CCl3 Br+CH3Br=HBr+CH2Br C2H+H2=C2H2+H OH+C2H2=C2H+H2O HCO+HBr=CH2O+Br HCO+HI=CH2O+I HCO+HCl=CH2O+Cl
CH2OH+HBr=CH3OH+Br CH2OH+HI=CH3OH+I CH2OH+HCl=CH3OH+Cl SiH3+HBr=SiH4+Br SiH3+HI=SiH4+I SiH3+HCl=SiH4+Cl H+SiH4=SiH3+H2 Cl+HO2=HCl+O2 Cl+H2O2=HCl+HO2 Br+HO2=HBr+O2 Br+H2O2=HBr+HO2 Cl+HO2=ClO+OH OH+Cl2=HOCl+Cl OH+Br2=HOBr+Br
NCO+H2=HNCO+H OH+HNCO=H2O+NCO H+HNCO=NH2+CO O+N2O=NO+NO NO+NO2=N+NO3 H+HNO=H2+NO OH+HNO=H2O+NO CH3+CH3OH=CH4+CH2OH CH3+HO2=CH4+O2 CH3+HO2=CH3O+OH CH3+OH=CH2OH+H CH3O+H=CH3+OH CO+HO2=CO2+OH CO+O2=CO2+O CO+NO2=CO2+NO CO+N2O=CO2+N2 H+CH3Cl=CH3+HCl H+CH3Br=CH3+HBr H+CH3I=CH3+HI
H+HF=H2+F H+F2=HF+F CH3+F2=CH3F+F Cl+HBr=HCl+Br Cl+HI=HCl+I Br+HI=HBr+I CH3+CH3Cl=CH4+CH2Cl CF3+HBr=CHF3+Br CF3+HI=CHF3+I CF3+HCl=CHF3+Cl CF3+Br2=CF3Br+Br CF3+I2=CF3I+I H+CF3Br=HBr+CF3 H+CF3Cl=HCl+CF3 CF3+Cl2=CF3Cl+Cl
PH2+HBr=PH3+Br SH+HBr=H2S+Br SH+HI=H2S+I CH3S+HBr=CH3SH+Br CH3S+HI=CH3SH+I NH2+HI=NH3+I NH2+HBr=NH3+Br C2H3+HBr=C2H4+Br C2H3+HCl=C2H4+Cl C2H3+CH4=C2H4+CH3 C2H3+HI=C2H4+I OH+C2H4=C2H3+H2O H+C2H5Cl=C2H5+HCl
SO2+O=SO3+O SO2+NO2=SO3+NO SO2+NO3=SO3+NO2 NO+O3=NO2+O2 O+NO2=NO+O2 O+O3=O2+O2 O+OCS=CO+SO O+CS2=CS+SO CO+SH=OCS+H CS+SH=CS2+H CH3+H2S=CH4+SH CH3+NH3=CH4+NH2 O+C2H6=OH+C2H5 CH3+OCS=CH3S+CO""".split()
def q(a,b,c,d,f):
    F=[('database','kinetics'),('numberOfFields','4')]
    for i,(fld,t) in enumerate((('reactants',a),('reactants',b),('products',c),('products',d)),1): F+=[(f'boolean{i}',' ' if i==1 else 'and'),(f'lp{i}',' '),(f'field{i}',fld),(f'relate{i}','='),(f'rp{i}',' '),(f'text{i}',t)]
    r=subprocess.run(['curl','-s','-f','-m','90','https://kinetics.nist.gov/kinetics/Search.jsp','--data',urllib.parse.urlencode(F)],capture_output=True); open(f,'wb').write(r.stdout); return len(r.stdout)
if __name__=='__main__':
    os.makedirs('raw/kin',exist_ok=True); n=0
    for r in dict.fromkeys(L):
        l,p=r.split('='); a,b=l.split('+'); c,d=p.split('+')
        for tag,x in (('f',(a,b,c,d)),('r',(c,d,a,b))):
            f=f'raw/kin/{r}.{tag}.html'
            if os.path.exists(f) and os.path.getsize(f)>1000: continue
            q(*x,f); n+=1; time.sleep(1)
            if n%40==0: print(n,flush=True)
    print('done',len(set(L)))
