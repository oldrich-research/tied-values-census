"""Sealed test 2 of pattern P5: ionic crystals not in the ThermoML set, freezing lines and heats from ILThermo."""
from r5_joint import *
from r5_labs import heats,W
import glob
from scipy.stats import spearmanr
def ion_name(n): return bool(ION.search(n))
def main(xmin=.7):
    Sn=collections.defaultdict(list); seen=set()
    for f in glob.glob(RAW+'/iln/*.json'):
        x=json.load(open(f)); ph=[p for p in x['phases'] if 'rystal' in p]
        if len(ph)!=1 or 'of pure' not in ph[0] or 'intercomp' in ph[0]: continue
        lab,cr=ph[0].split(' of pure ',1)
        if lab.strip() not in ('Crystal','Crystal 1'): continue
        names=[c['name'] for c in x['components']]
        if len(names)!=2 or cr not in names: continue
        ot=names[1-names.index(cr)]; mw={c['name']:float(c['mw']) for c in x['components']}
        hd=[h[0] for h in x['dhead']]; cons={}
        for c in (x.get('constr') or []):
            cons[c if isinstance(c,str) else str(c[0])]=c
        it=next((i for i,h in enumerate(hd) if 'emperature' in h),None); ix=next((i for i,h in enumerate(hd) if re.match(r'(Mole|Mass) fraction of ',h)),None); ip=next((i for i,h in enumerate(hd) if h.startswith('Pressure')),None)
        if it is None or ix is None: continue
        who=hd[ix].split(' fraction of ',1)[1]
        for row in x['data']:
            try: T=float(row[it][0]); v=float(row[ix][0]); p=float(row[ip][0]) if ip is not None else 101.
            except (ValueError,IndexError): continue
            if p>1000: continue
            if hd[ix].startswith('Mass'): v=(v/mw[who])/(v/mw[who]+(1-v)/mw[ot if who==cr else cr])
            Sn[(cr,ot,x['ref']['full'])].append((v if who==cr else 1-v,T,.5))
    H=heats(); old={r['crystal'] for r in __import__('csv').DictReader((l for l in open(OUT+'/R5_joint.tsv') if l[0]!='#'),delimiter='\t')}
    # exclude crystals whose key was used before under another name: compare names loosely
    norm=lambda s:re.sub(r'[^a-z0-9]','',s.lower().replace('amide','imide').replace('p-toluenesulfonate','4-methylbenzenesulfonate').replace('tosylate','4-methylbenzenesulfonate').replace('n-butyl','1-butyl'))
    oldn={norm(o) for o in old}; rows=[]
    by=collections.defaultdict(list)
    for (cr,ot,ref),q in Sn.items():
        if ion_name(ot) or not ion_name(cr) or norm(cr) in oldn: continue
        q=np.array(q); pure=q[q[:,0]>=.99999]
        if len(pure): T0=med(pure[:,1])
        else: continue
        z=q[(q[:,0]>=xmin)&(q[:,0]<.9995)&(q[:,1]<T0+2)]
        if len(z)<3 or z[:,0].max()<.8: continue
        by[cr].append((ot,ref,z,T0,True))
    for cr,ser in sorted(by.items()):
        if len({s[0] for s in ser})<2: continue
        hv=[(('Warsaw' if W.search(ref) or W.search(full) else ref),h) for ref,full,h,u,m,meta,p in H.get(cr,[]) if not meta]
        if not hv: continue
        labs=collections.defaultdict(list)
        for l,h in hv: labs[l].append(h)
        lm={l:float(np.median(h)) for l,h in labs.items()}; hc=float(np.median(list(lm.values())))
        Hf,s,chi,n=joint(ser); Tm=med([x[3] for x in ser]); reflab={('Warsaw' if W.search(x[1]) else x[1][:25]) for x in ser}
        first=lm.get('Warsaw') if 'Warsaw' in reflab else None
        rows.append([cr,len(ser),len({x[0] for x in ser}),n,Tm,Hf/1000,s*Hf/1000,hc,len(lm),float(np.log(Hf/1000/hc)),s,hc*1000/Tm/R,Hf/Tm/R,'; '.join(f'{l}:{h:g}' for l,h in lm.items())[:400],'; '.join(sorted(reflab))[:200],first])
    tsv('R5_new_crystals.tsv','crystal n_lines n_partners n_points Tm H_lines s_H H_cal n_labs d s S_cal_over_R S_lines_over_R heats_by_lab line_labs H_cal_line_lab'.split(),rows,'sealed test 2: ionic crystals not in ThermoML set'); return rows
if __name__=='__main__':
    rows=main(); print(len(rows),'new ionic crystals with >=2 neutral partners and own Tm;', sum(r[2]>=3 for r in rows),'with >=3')
    for lim in (3,2):
        q=[r for r in rows if r[2]>=lim]; d=np.array([r[9] for r in q]); sc=np.array([r[11] for r in q])
        if len(q)>4: print('partners>=',lim,len(q),'median d %.2f S %.2f'%(np.median(d),mad(d)),'share |d|>.35 %.2f'%np.mean(np.abs(d)>.35),'rho(d,S_cal) %.2f p1 %.4f'%spearmanr(d,sc,alternative='less'))
    for r in sorted(rows,key=lambda r:-abs(r[9])): print(f"{r[0][:60]:60s} lines {r[1]}/{r[2]} Tm {r[4]:.0f} H_lines {r[5]:.1f}±{r[6]:.1f} cal {r[7]:.1f} d {r[9]:+.2f} s {r[10]:.2f} S/R {r[12]:.1f} vs {r[11]:.1f} | {r[13][:120]} | lines: {r[14][:40]}")
