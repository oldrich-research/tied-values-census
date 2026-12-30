"""Fourier disentangling of Gaia epoch RVS spectra. Models: M (moving only), MS (moving + at rest), MA (moving + antiphase companion, K2 free).
chi2 as a function of K1. usage: disent2.py id [id ...]"""
import sys,numpy as np
sys.path.insert(0,'code')
from disent import load,rv,orb
from scipy.optimize import least_squares
Z=np.load('data/as.npz',allow_pickle=True); KN=list(Z['K']); IDX={s:i for i,s in enumerate(Z['ID'])}; Bz=np.load('data/asg.npz')['B']
c0=299792.458
def prep(S):
    t,F,E=load(S); n=F.shape[1]; lam=np.linspace(846,870,n)
    lo,hi=847.2,868.8; N=1024; ll=np.linspace(np.log(lo),np.log(hi),N); dv=(ll[1]-ll[0])*c0
    G=[];sg=[];keep=[]
    for j in range(len(t)):
        ok=np.isfinite(F[j]); 
        if ok[(lam>lo)&(lam<hi)].mean()<.97: continue
        f=np.interp(np.exp(ll),lam[ok],F[j][ok]); e=np.interp(np.exp(ll),lam[ok],E[j][ok]); 
        # continuum: divide by a slow polynomial fit of ratio to median later
        G.append(f); sg.append(np.median(e)*np.sqrt((lam[1]-lam[0])/((np.exp(ll[1])-np.exp(ll[0]))))*1.0); keep.append(j)
    G=np.array(G); sg=np.array(sg); t=t[keep]; med=np.median(G,0); x=np.linspace(-1,1,N)
    for j in range(len(t)):
        r=G[j]/med; p=np.polynomial.legendre.legfit(x,r,4); G[j]/=np.polynomial.legendre.legval(x,p)
    G=G-1; tap=np.clip(np.minimum(np.arange(N),np.arange(N)[::-1])/40,0,1); tap=.5-.5*np.cos(np.pi*tap); G=(G-0)*tap
    return t,G,sg,dv,N
def chi2(D,sg,vs,dv,N,kmin=3,kmax=300):
    """vs: list of velocity vectors (epochs), one per component. D: rfft of spectra."""
    k=np.arange(kmin,kmax); ph=[np.exp(-2j*np.pi*k[None,:]*(v[:,None]/dv)/N) for v in vs]; w=1/sg**2; m=len(vs)
    A=np.empty((len(k),m,m),complex); b=np.empty((len(k),m),complex); Dk=D[:,kmin:kmax]
    for a in range(m):
        b[:,a]=np.sum(w[:,None]*np.conj(ph[a])*Dk,0)
        for q in range(m): A[:,a,q]=np.sum(w[:,None]*np.conj(ph[a])*ph[q],0)
    A+=np.eye(m)[None]*w.sum()*1e-6
    x=np.linalg.solve(A,b[...,None])[...,0]; r=Dk-sum(ph[a]*x[None,:,a] for a in range(m))
    return np.sum(w[:,None]*abs(r)**2)*2/N,x,2*len(k)*(len(vs[0])-m)
def run(S,verbose=True):
    j=IDX[S]; d=dict(zip(KN,Z['D'][j])); P,e,w,T=d['period'],d['eccentricity'],np.radians(d['arg_periastron']),d['t_periastron']; Ks=d['semi_amplitude_primary']; plx=d['parallax']-Bz[j,0]
    Kp=29.7847*d['semi_major_axis']/plx*np.sin(np.radians(d['inclination']))/((P/365.25)*np.sqrt(1-e*e)); g=d['center_of_mass_velocity']
    t,G,sg,dv,N=prep(S); D=np.fft.rfft(G,axis=1); o=orb(t,P,e,w,T)
    grid=np.arange(0,3.2*max(Ks,Kp)+6,1.); c1=np.array([chi2(D,sg,[g+K*o],dv,N)[0] for K in grid]); dof=chi2(D,sg,[g+Ks*o],dv,N)[2]
    c2=np.array([chi2(D,sg,[g+K*o,0*o],dv,N)[0] if K>.5 else np.nan for K in grid])
    f=c2[np.isfinite(c2)].min()/dof
    def mn(c,m_=1):
        i=np.nanargmin(c); 
        if i in(0,len(c)-1): return grid[i],np.nan,c[i]
        a,b_,_=np.polyfit(grid[i-1:i+2],c[i-1:i+2],2); return -b_/(2*a),np.sqrt(f/a) if a>0 else np.nan,c[i]
    k1=mn(c1); k2=mn(c2)
    # antiphase companion: K1 near best, scan K2
    best=(np.inf,0,0)
    for K in np.arange(.6*Ks,2.6*Kp+3,2.):
        for q in np.arange(.8,6,.4):
            x=chi2(D,sg,[g+K*o,-q*K*o],dv,N)[0]
            if x<best[0]: best=(x,K,q*K)
    V=rv(S); vb=np.nanmedian(V[:,3])
    print(f"{S} G{d['phot_g_mean_mag']:.1f} col {d['bp_rp']:.2f} P {P:.1f} n {len(t)} vbroad {vb:.0f} | K_spec {Ks:.2f} K_phot {Kp:.2f} | M: K {k1[0]:.1f}±{k1[1]:.1f} chi2/dof {k1[2]/dof:.3f} | +rest: K1 {k2[0]:.1f}±{k2[1]:.1f} dchi2 {(k1[2]-k2[2])/f:.0f} | +antiphase: K1 {best[1]:.1f} K2 {best[2]:.1f} dchi2 {(k1[2]-best[0])/f:.0f}",flush=True)
    return dict(S=S,g=g,D=D,sg=sg,dv=dv,N=N,o=o,k1=k1,k2=k2,best=best)
if __name__=='__main__':
    for S in sys.argv[1:]:
        try: run(S)
        except Exception as ex: print(S,'ERR',ex)
