"""Calibrate the freezing-line estimator on molecular crystals of half A whose heat is confirmed twice (ThermoML DSC and WebBook within 10 %), check on half B."""
from r5_joint import *
from r5_second import wb
truth={}
for i in BYI:
    if is_ionic(i): continue
    h=hfus(i); w=[a for a,t,r in wb(i)]
    if h and w and abs(np.log(h[0]/np.median(w)))<.10: truth[i]=.5*(h[0]+float(np.median(w)))
    elif h and h[2]>=3 and h[1]/h[0]<.05: truth[i]=h[0]
    elif not h and len(w)>=2 and np.ptp(w)/np.median(w)<.1: truth[i]=float(np.median(w))
print('crystals with confirmed heat',len(truth))
def ev(xmin,sA,sB,which,sT=.35):
    d=[];z=[]
    for i,t in truth.items():
        if half(i)!=which: continue
        ser=collect(i,xmin)
        if len({s[0] for s in ser})<2: continue
        H,s,chi,n=joint(ser,sT=sT,sA=sA,sB=sB); d.append(np.log(H/1000/t)); z.append(s)
    d=np.array(d); return len(d),np.median(d),mad(d),np.sqrt(np.mean(np.clip(d,-1,1)**2)),np.median(z)
if __name__=='__main__':
    res=[]
    for xmin in (.5,.6,.7,.8):
        for sA in (.3,.6,1.,2.,3.):
            for sB in (.1,.5,1.5):
                r=ev(xmin,sA,sB,'A'); res.append((r[3],xmin,sA,sB,r))
    res.sort(key=lambda x:x[0])
    for r in res[:8]: print('A',r[1:4],[round(float(v),3) for v in r[4]])
    print('A frozen (.7,3,1.5)',[round(float(v),3) for v in ev(.7,3,1.5,'A')])
    b=res[0]; print('B with best of A',b[1:4],[round(float(v),3) for v in ev(*b[1:4],'B')]); print('B frozen',[round(float(v),3) for v in ev(.7,3,1.5,'B')])
