import sys; sys.argv=['x','all']
exec(open('code/r6_glacier.py').read().split("if __name__=='__main__':")[0])
import csv
for name in ('PLACE','ARGENTIERE','TS.TUYUKSUYSKIY','MITTIVAKKAT','DANIELS','HANSBREEN','QASSINNGUIT SERMIAT','ROLLESTON','TUNGNAARJOKULL'):
    print('##',name)
    for r in C:
        if GL[r['glacier_id']][0]==name and (float(r['end_date'][:4])-float(r['begin_date'][:4])>=9 or name in('PLACE',)):
            T=dec(r['end_date'])-dec(r['begin_date']); g=r['glacier_id']
            ys=[y for y in range(1900,2027) if dec(r['begin_date'])+.5<y+.75<=dec(r['end_date'])+.5]; hv=[MB[g][y][0] for y in ys if y in MB[g]]
            print('  ',r['begin_date'],r['end_date'],'dh',r['elevation_change'],'±',r['elevation_change_unc'],'dV',r['volume_change'],'area',r['area'],'-> %.2f mwe/yr'%(f(r['elevation_change'])*.85/T),'stakes %.2f (%d/%d)'%(np.mean(hv) if hv else np.nan,len(hv),len(ys)),r['begin_platform'],r['begin_method'],r['end_method'],r['references'][:60],'|',r['remarks'][:120])
    g=[k for k,v in GL.items() if v[0]==name]
    for k in g: print('   MB remarks:',[x[:200] for x in RM[k] if x][:4],'areas',sorted({round(v[2]/1e6,2) for v in MB[k].values() if np.isfinite(v[2])})[:8])
