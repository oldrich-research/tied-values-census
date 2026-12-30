import urllib.request,json,time,os
N='Ceres Vesta Pallas Hygiea Kalliope Eugenia Sylvia Antiope Minerva Camilla Hermione Elektra Kleopatra Emma Huenna Alauda Pulcova Daphne Euphrosyne Patroclus Hektor Lutetia Ida Mathilde Eros Psyche Thisbe Bamberga Roxane Isberga Herculina Nemausa Loreley Davida Interamnia Juno Europa Cybele Amphitrite Diotima Egeria Iris Hebe Flora Eunomia Themis Fortuna Aglaja Doris Massalia Metis Melpomene Palma Euryome Amalia Ostro Frostia Berna Romulus Bettina Eurydike'.split()
for n in N:
    f=f'raw/ast/{n}.json'
    if os.path.exists(f): continue
    try:
        x=urllib.request.urlopen(f'https://ssp.imcce.fr/webservices/ssodnet/api/datacloud.php?-name={n}&-resource=Masses&-mime=json',timeout=60).read(); open(f,'wb').write(x)
    except Exception as e: print(n,e)
    time.sleep(.4)
import collections
c=collections.Counter(); per={}
for n in N:
    try: d=json.load(open(f'raw/ast/{n}.json'))
    except Exception: continue
    for q in d.get('data',[]):
        m=q['datacloud'].get('masses',[]); per[n]=collections.Counter(x['method'] for x in m); c.update(per[n])
print(c); print({k:dict(v) for k,v in per.items() if any(not x in('DEFLECT','EPHEM') for x in v)})
