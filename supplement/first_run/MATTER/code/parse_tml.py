"""Parse NIST ThermoML archive (JSON) -> sqlite: one row per (dataset, property) + points."""
import json,glob,sqlite3,os,sys
from multiprocessing import Pool
RAW='raw/tml'
def aslist(x): return [] if x is None else (x if isinstance(x,list) else [x])
def firstval(d):
    for k,v in d.items():
        if k!='tml_elements' and not isinstance(v,(dict,list)): return v
def one(f):
    try: d=json.load(open(f,encoding='utf-8'))
    except Exception as e: return ('ERR',f,str(e))
    c=d.get('Citation',{}); doi=c.get('sDOI') or os.path.relpath(f,RAW)[:-5]
    cit=(doi,c.get('yrPubYr'),(aslist(c.get('sAuthor')) or [''])[0],c.get('sPubName'),c.get('sTitle'))
    comp={}
    for k in aslist(d.get('Compound')):
        n=k.get('RegNum',{}).get('nOrgNum')
        pur=[]
        for s in aslist(k.get('Sample')):
            for p in aslist(s.get('purity')):
                pur.append([p.get(q) for q in ('nPurityMass','nPurityMol','nPurityVol') if p.get(q) is not None])
        comp[n]=(k.get('sStandardInChIKey') or k.get('sStandardInChI') or (aslist(k.get('sCommonName')) or ['?'])[0],
                 (aslist(k.get('sCommonName')) or ['?'])[0],k.get('sFormulaMolec'),pur)
    out=[]
    for pm in aslist(d.get('PureOrMixtureData')):
        cs=[comp.get(x.get('RegNum',{}).get('nOrgNum'),('?','?',None,[])) for x in aslist(pm.get('Component'))]
        phases=[p.get('ePhase') for p in aslist(pm.get('PhaseID'))]
        def lab(idd,ph):
            t=idd
            ty=t.get('VariableType') or t.get('ConstraintType') or {}
            nm=firstval(ty); rn=t.get('RegNum',{}).get('nOrgNum') if isinstance(t.get('RegNum'),dict) else None
            s=str(nm)
            if rn is not None: s+='|'+comp.get(rn,('?',))[0]
            if ph: s+='|@'+str(ph)
            return s
        cons=[]
        for k in aslist(pm.get('Constraint')):
            ph=(k.get('ConstraintPhaseID') or {}).get('eConstraintPhase')
            cons.append((lab(k.get('ConstraintID',{}),ph),k.get('nConstraintValue')))
        vs={}
        for v in aslist(pm.get('Variable')):
            ph=(v.get('VarPhaseID') or {}).get('eVarPhase')
            vs[v.get('nVarNumber')]=lab(v.get('VariableID',{}),ph)
        props={}
        for p in aslist(pm.get('Property')):
            pid=p.get('Property-MethodID',{}); g=pid.get('PropertyGroup',{})
            gn=[k for k in g if k!='tml_elements'][0]; q=g[gn]
            how=q.get('eMethodName') or q.get('sMethodName') or ('PRED:'+str(q.get('Prediction',{}).get('ePredictionType') or q.get('Prediction'))[:80] if q.get('Prediction') else None) or ('EVAL' if q.get('CriticalEvaluation') else None)
            rn=pid.get('RegNum'); rn=rn.get('nOrgNum') if isinstance(rn,dict) else None
            rp=(p.get('RefPhaseID') or {}).get('eRefPhase')
            props[p.get('nPropNumber')]=dict(group=gn,prop=q.get('ePropName'),method=how,pcomp=comp.get(rn,(None,))[0] if rn is not None else None,
                pphase=(p.get('PropPhaseID') or [{}])[0].get('ePropPhase') if isinstance(p.get('PropPhaseID'),list) else (p.get('PropPhaseID') or {}).get('ePropPhase'),
                refphase=rp,pres=p.get('ePresentation'),std=p.get('eStandardState'),conf=[u.get('nCombUncertLevOfConfid') for u in aslist(p.get('CombinedUncertainty'))],
                rt=p.get('nRefTemp'),rpq=p.get('nRefPressure'),pts=[])
        for nv in aslist(pm.get('NumValues')):
            va={vs.get(v.get('nVarNumber'),'?'):v.get('nVarValue') for v in aslist(nv.get('VariableValue'))}
            for pv in aslist(nv.get('PropertyValue')):
                u=None
                for cu in aslist(pv.get('CombinedUncertainty')):
                    if cu.get('nCombExpandUncertValue') is not None: u=cu['nCombExpandUncertValue']; break
                    if cu.get('nCombStdUncertValue') is not None: u=2*cu['nCombStdUncertValue']; break
                if u is None:
                    for cu in aslist(pv.get('PropUncertainty')):
                        if cu.get('nExpandUncertValue') is not None: u=cu['nExpandUncertValue']; break
                        if cu.get('nStdUncertValue') is not None: u=2*cu['nStdUncertValue']; break
                rep=pv.get('PropRepeatability') or {}
                if pv.get('nPropNumber') in props:
                    props[pv['nPropNumber']]['pts'].append((va,pv.get('nPropValue'),u,rep.get('nPropRepeatValue') if isinstance(rep,dict) else None))
        for p in props.values():
            out.append((cit,cs,phases,cons,p,pm.get('eExpPurpose')))
    return ('OK',out)
if __name__=='__main__':
    fs=sorted(glob.glob(RAW+'/**/*.json',recursive=True))
    db='/tmp/tml.db'
    if os.path.exists(db): os.remove(db)
    con=sqlite3.connect(db)
    con.execute('''create table ds(id integer primary key,doi,year int,author,journal,title,nc int,keys,names,formulas,purity,phases,cons,grp,prop,method,pcomp,pphase,refphase,pres,std,conf,reftemp,refp,purpose,npt int,vars)''')
    con.execute('create table pt(ds int,v,val real,u real,rep real)')
    i=0;err=0
    with Pool(12) as p:
        for r in p.imap_unordered(one,fs,chunksize=20):
            if r[0]=='ERR': err+=1; print(r); continue
            for cit,cs,ph,cons,pr,pur in r[1]:
                i+=1
                con.execute('insert into ds values(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',(i,cit[0],cit[1],cit[2],cit[3],cit[4],len(cs),'+'.join(sorted(c[0] for c in cs)) ,'+'.join(c[1] for c in sorted(cs)),'+'.join(str(c[2]) for c in sorted(cs)),json.dumps([c[3] for c in sorted(cs)]),json.dumps(ph),json.dumps(cons),pr['group'],pr['prop'],pr['method'],pr['pcomp'],pr['pphase'],pr['refphase'],pr['pres'],pr['std'],json.dumps(pr['conf']),pr['rt'],pr['rpq'],pur,len(pr['pts']),json.dumps(sorted({k for q in pr['pts'][:3] for k in q[0]}))))
                con.executemany('insert into pt values(?,?,?,?,?)',[(i,json.dumps(a),b,c,e) for a,b,c,e in pr['pts']])
    con.execute('create index a on pt(ds)'); con.execute('create index b on ds(prop,nc)')
    con.commit(); print('files',len(fs),'errors',err,'datasets',i,'points',con.execute('select count(*) from pt').fetchone())
