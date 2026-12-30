"""R10: isotropy of periastron in Gaia SB1 orbits. look|sealed|all"""
import csv,glob,sys,os,numpy as np
mode=sys.argv[1] if len(sys.argv)>1 else 'look'
f=lambda x: float(x) if x not in('',None) else np.nan
K=['period','eccentricity','eccentricity_error','arg_periastron','arg_periastron_error','semi_amplitude_primary','semi_amplitude_primary_error','gof','rv_n_good_obs_primary','phot_g_mean_mag','bp_rp','parallax','conf_spectro_period','significance','flags','ra','dec','center_of_mass_velocity','t_periastron','parallax_error']
if not os.path.exists('data/sb1.npz'):
    seen={}
    for fn in glob.glob('raw/sb_[0-9]*.csv'):
        for r in csv.DictReader(open(fn)): seen[r['source_id']]=[f(r[k]) for k in K]
    ids=np.array(list(seen),dtype=np.int64); np.savez_compressed('data/sb1.npz',ids=ids,D=np.array([seen[str(i)] for i in ids]))
z=np.load('data/sb1.npz'); D=z['D']; ids=z['ids']; c={k:D[:,j] for j,k in enumerate(K)}
half=(ids//128)%2==0; S={'look':half,'sealed':~half,'all':half|~half}[mode]
w=np.radians(c['arg_periastron']); P=c['period']; e=c['eccentricity']; es=e/c['eccentricity_error']; col=c['bp_rp']; MG=c['phot_g_mean_mag']+5*np.log10(np.maximum(c['parallax'],1e-3)/100)
base=S&(e>.03)&(es>5)&np.isfinite(w)
def rep(m,l):
    m=m&base; n=m.sum()
    if n<80: return
    q=1/np.sqrt(2*n); s_,c_,c2,s2=np.sin(w[m]).mean(),np.cos(w[m]).mean(),np.cos(2*w[m]).mean(),np.sin(2*w[m]).mean()
    print(f"{l:34s} N {n:7d} <sin> {s_:7.4f} ({s_/q:5.1f}) <cos> {c_:7.4f} ({c_/q:5.1f}) <cos2> {c2:7.4f} ({c2/q:5.1f}) <sin2> {s2:7.4f} ({s2/q:5.1f})")
if __name__=='__main__':
    print(mode,len(ids),'orbits',base.sum()); rep(base,'all')
    pb=(0,1,2,3,5,10,20,50,100,300,1000,1e6); cb=((-1,.5,'hot'),(.5,1,'solar'),(1,1.5,'cool'),(1.5,9,'red'))
    for lo,hi in zip(pb[:-1],pb[1:]): rep((P>=lo)&(P<hi),f'P {lo}-{hi}')
    for lo,hi,n in cb: rep((col>=lo)&(col<hi),n)
    for lo,hi,n in cb:
        for l2,h2 in zip(pb[:-1],pb[1:]): rep((col>=lo)&(col<hi)&(P>=l2)&(P<h2),f'  {n} P {l2}-{h2}')
    gi=(MG<3)&(col>1); 
    for l2,h2 in zip(pb[:-1],pb[1:]): rep(gi&(P>=l2)&(P<h2),f'  giants P {l2}-{h2}')
    for lo,hi in((.03,.1),(.1,.2),(.2,.4),(.4,.6),(.6,.8),(.8,1)): rep((e>=lo)&(e<hi),f'e {lo}-{hi}')
