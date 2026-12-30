"""Compare the frozen forced heats of fusion (data/R5_joint.tsv) with calorimetric values from other sources: NIST WebBook tables (molecular), ILThermo (ionic)."""
from lib import *
import csv,glob,html
def wb(key):
    f=f'{RAW}/wb/{key}.html'
    if not os.path.exists(f): return []
    s=open(f,errors='ignore').read(); m=re.search(r'<h3[^>]*>Enthalpy of fusion</h3>(.*?)</table>',s,re.S)
    out=[]
    if m:
        for tr in re.findall(r'<tr class="exp">(.*?)</tr>',m.group(1),re.S):
            td=[html.unescape(re.sub('<[^>]+>','',x)).strip() for x in re.findall(r'<td[^>]*>(.*?)</td>',tr,re.S)]
            try: out.append((float(re.sub(r'[^\d.].*','',td[0])),td[1],td[2]))
            except ValueError: pass
    return out
def main():
    rows=[r for r in csv.DictReader((l for l in open(OUT+'/R5_joint.tsv') if l[0]!='#'),delimiter='\t')]; out=[]
    for r in rows:
        w=wb(r['key']) if r['class']=='mol' else []
        if not w: continue
        Tm=float(r['Tm']); v=[a for a,t,ref in w if not t or abs(float(re.sub(r'[^\d.]','',t).rstrip('.') or Tm)-Tm)<25]
        if not v: continue
        h=float(np.median(v)); H=float(r['H_lines']); s=float(r['s_H'])/H; d=np.log(H/h); hc=float(r['H_cal']) if r['H_cal'] else None
        out.append([r['key'],r['crystal'],r['half'],r['n_lines'],r['n_papers'],Tm,H,float(r['s_H']),hc,h,len(v),float(np.ptp(v)/h),float(d),float(np.hypot(s,.03)),float(np.log(hc/h)) if hc else None,'; '.join(f'{a} ({b} K, {c})' for a,b,c in w)[:300]])
    tsv('R5_second_calorimetry.tsv','key crystal half n_lines n_papers Tm H_lines s_H H_cal_ThermoML H_WebBook n_WB spread_WB d_lines_WB s d_cal_WB WebBook_values'.split(),out); return out
if __name__=='__main__':
    o=main(); print(len(o)); d=np.array([x[12] for x in o]); s=np.array([x[13] for x in o]); summary(d,s,'lines vs WebBook'); b=[x for x in o if x[14] is not None]; summary([x[14] for x in b],[.03]*len(b),'ThermoML DSC vs WebBook')
    nw=[x for x in o if x[8] is None]; print('never had a ThermoML heat:',len(nw)); summary([x[12] for x in nw],[x[13] for x in nw],'  pure prediction')
    for x in sorted(o,key=lambda x:-abs(x[14] if x[14] is not None else x[12]))[:40]: print(f"{x[1][:36]:36s} lines {x[3]}/{x[4]} H_lines {x[6]:.1f}±{x[7]:.1f} DSC(ThermoML) {x[8] if x[8] is None else round(x[8],1)} WebBook {x[9]:.1f} (n{x[10]}, spread {x[11]:.2f}) d_lines {x[12]:+.2f} d_DSC {x[14] if x[14] is None else round(x[14],2)}")
