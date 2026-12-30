import numpy as np,hashlib,csv
def half(name): return 'A' if int(hashlib.sha1(name.encode()).hexdigest()[0],16)<8 else 'B'
def rd(f): return list(csv.DictReader(open(f,encoding='utf8'),delimiter='\t'))
def wmean(v,s):
    v=np.array(v,float);s=np.array(s,float);w=1/s**2;m=(w*v).sum()/w.sum();e=w.sum()**-.5
    b=(((v-m)**2*w).sum()/(len(v)-1))**.5 if len(v)>1 else 1
    return m,e*max(1,b),b
def summary(name,d,p):
    d=np.array(d,float);p=np.array(p,float);n=len(d)
    q=np.percentile(p,[16,84]);s=max(1,(q[1]-q[0])/2);S=1.4826*np.median(abs(d-np.median(d)))
    a=abs(p)
    print(f'{name:34s} N={n:5d} med d={np.median(d):+.4g} med pull={np.median(p):+.2f} S={S:.4g} s={s:.2f} rawhw={(q[1]-q[0])/2:.2f} >2:{(a>2).mean():.3f} >3:{(a>3).mean():.3f} >5:{(a>5).mean():.3f} fail={int(((a/s>=4)&(abs(d)>=3*S)).sum())}')
    return s,S
def sign_p(x):
    """two-sided sign test"""
    from scipy.stats import binomtest
    x=np.array(x);k=(x>0).sum();n=(x!=0).sum()
    return k,n,(binomtest(int(k),int(n)).pvalue if n else 1)
