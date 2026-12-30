"""Flatten the NIST ThermoML archive (v2020-09-30) into one sqlite file.
usage: 01_flatten_thermoml.py ThermoML.tgz out.sqlite
ds(id,doi,year,ncomp,keys,names,prop,method,phase,phases,cons,vars,npts,level,presentation,kind)
rows are kept as json: [[var values...],value,expanded_unc or null]"""
import sys,tarfile,json,sqlite3
src,out=sys.argv[1:3]
db=sqlite3.connect(out); c=db.cursor()
c.executescript("""drop table if exists ds; drop table if exists cmp; drop table if exists cit;
create table ds(id integer primary key,doi text,year int,block text,kind text,ncomp int,keys text,names text,prop text,method text,phase text,phases text,refphase text,pres text,solvent text,cons text,vars text,npts int,lev real,data text);
create table cmp(key text,name text,formula text);
create table cit(doi text primary key,title text,authors text,journal text,year int);""")
def lst(x): return x if isinstance(x,list) else ([] if x is None else [x])
def one(d):
    for k,v in d.items():
        if k!='tml_elements' and not isinstance(v,(dict,list)): return v
def meth(pm):
    g=pm.get('PropertyGroup',{})
    for k,v in g.items():
        if k!='tml_elements' and isinstance(v,dict): return v.get('ePropName'),(v.get('eMethodName') or v.get('sMethodName') or (json.dumps(v.get('CriticalEvaluation') or v.get('Prediction') or '')[:80])),k
    return None,None,None
def ident(o,idk,tyk,cmpn):
    vt=o.get(idk,{}); t=vt.get(tyk,{}); lab=one(t) if t else None
    r=vt.get('RegNum'); comp=None
    if r: comp=cmpn.get(lst(r)[0].get('nOrgNum'))
    return lab,comp
nid=0; seen={}
tf=tarfile.open(src,'r|gz')
nf=0;bad=0
for m in tf:
    if not m.name.endswith('.json'): continue
    try: d=json.load(tf.extractfile(m))
    except Exception as e: bad+=1; continue
    nf+=1
    cit=d.get('Citation',{}); doi=cit.get('sDOI') or m.name[:-5]; year=cit.get('yrPubYr')
    c.execute('insert or ignore into cit values(?,?,?,?,?)',(doi,cit.get('sTitle'),'; '.join(lst(cit.get('sAuthor'))),cit.get('sPubName'),year))
    comp={}
    for x in lst(d.get('Compound')):
        n=lst(x.get('RegNum'))[0].get('nOrgNum') if x.get('RegNum') else None
        key=x.get('sStandardInChIKey') or (lst(x.get('sCommonName')) or ['?'])[0]
        nm=(lst(x.get('sCommonName')) or [key])[0]
        comp[n]=(key,nm)
        if key not in seen: seen[key]=1; c.execute('insert into cmp values(?,?,?)',(key,nm,x.get('sFormulaMolec')))
    for kind,blk,num in (('mix','PureOrMixtureData','nPureOrMixtureDataNumber'),('rxn','ReactionData','nReactionDataNumber')):
        for b in lst(d.get(blk)):
            if kind=='mix': comps=[lst(x['RegNum'])[0]['nOrgNum'] for x in lst(b.get('Component'))]
            else: comps=[lst(x['RegNum'])[0]['nOrgNum'] for x in lst(b.get('Participant'))]
            idx={n:i for i,n in enumerate(comps)}
            phases=[str(p.get('ePhase') or one(p))+(('#%s'%idx.get(lst(p['RegNum'])[0].get('nOrgNum'))) if p.get('RegNum') else '') for p in lst(b.get('PhaseID'))]
            cons=[]
            for x in lst(b.get('Constraint')):
                l,cc=ident(x,'ConstraintID','ConstraintType',idx); cons.append([l,cc,one(x.get('ConstraintPhaseID',{})) ,x.get('nConstraintValue')])
            vs={};order=[]
            for x in lst(b.get('Variable')):
                l,cc=ident(x,'VariableID','VariableType',idx); vs[x['nVarNumber']]=len(order); order.append([l,cc,one(x.get('VarPhaseID',{}))])
            solv=json.dumps([idx.get(lst(r)[0].get('nOrgNum') if isinstance(r,(list,dict)) else None) for s in lst(b.get('Solvent')) for r in lst(s.get('RegNum'))])
            props={}
            for p in lst(b.get('Property')):
                pm=p.get('Property-MethodID',{}); pn,mt,gr=meth(pm)
                r=pm.get('RegNum'); pc=idx.get(lst(r)[0].get('nOrgNum')) if r else None
                ph=one(p.get('PropPhaseID',{}) if isinstance(p.get('PropPhaseID'),dict) else (lst(p.get('PropPhaseID')) or [{}])[0])
                rp=p.get('RefPhaseID'); rp=one(lst(rp)[0]) if rp else None
                lev=None
                for cu in lst(p.get('CombinedUncertainty')): lev=cu.get('nCombUncertLevOfConfid')
                pres=[p.get('ePresentation'),p.get('eRefStateType'),p.get('eStandardState'),pc]
                props[p['nPropNumber']]=dict(name=pn,m=mt,phase=ph,rp=rp,pres=pres,lev=lev,rows=[])
            for nv in lst(b.get('NumValues')):
                v=[None]*len(order)
                for x in lst(nv.get('VariableValue')): v[vs[x['nVarNumber']]]=x['nVarValue']
                for x in lst(nv.get('PropertyValue')):
                    u=None
                    for cu in lst(x.get('CombinedUncertainty')): u=cu.get('nCombExpandUncertValue') or (2*cu['nCombStdUncertValue'] if cu.get('nCombStdUncertValue') else None)
                    if u is None:
                        for cu in lst(x.get('PropUncertainty')): u=cu.get('nExpandUncertValue') or (2*cu['nStdUncertValue'] if cu.get('nStdUncertValue') else None)
                    if x['nPropNumber'] in props: props[x['nPropNumber']]['rows'].append([v,x['nPropValue'],u])
            for pnum,p in props.items():
                if not p['rows']: continue
                nid+=1
                c.execute('insert into ds values(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',(nid,doi,year,str(b.get(num)),kind,len(comps),'|'.join(comp[n][0] for n in comps),'|'.join(comp[n][1] for n in comps),p['name'],p['m'],p['phase'],json.dumps(phases),p['rp'],json.dumps(p['pres']),solv,json.dumps(cons),json.dumps(order),len(p['rows']),p['lev'],json.dumps(p['rows'],separators=(',',':'))))
    if nf%500==0: db.commit(); print(nf,nid,bad,flush=True)
c.executescript('create index i1 on ds(prop); create index i2 on ds(keys);'); db.commit(); print('done',nf,nid,bad)
