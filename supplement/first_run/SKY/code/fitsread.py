"""Minimal FITS binary table reader (first BINTABLE extension)"""
import numpy as np
def read(fn,cols=None):
    f=open(fn,'rb')
    def hdr():
        H={}
        while True:
            b=f.read(2880).decode('latin1')
            for k in range(0,2880,80):
                c=b[k:k+80]
                if c[:3]=='END' and not c[3:].strip(): return H
                if c[8:10]=='= ':
                    v=c[10:]; 
                    if v.strip().startswith("'"): v=v.strip()[1:].split("'")[0].strip()
                    else: v=v.split('/')[0].strip()
                    H[c[:8].strip()]=v
    H=hdr(); n=abs(int(H.get('BITPIX',8)))//8*(np.prod([int(H[f'NAXIS{i+1}']) for i in range(int(H['NAXIS']))]) if int(H['NAXIS']) else 0); f.seek(int(np.ceil(n/2880))*2880,1); H=hdr()
    T={'E':'>f4','D':'>f8','J':'>i4','K':'>i8','I':'>i2','B':'u1','L':'S1','A':'S'}
    dt=[]
    for i in range(1,int(H['TFIELDS'])+1):
        t=H[f'TFORM{i}']; m=''.join(x for x in t if x.isdigit()) or '1'; m=int(''.join([c for c in t[:len(t)-1] if c.isdigit()]) or 1); ty=[c for c in t if c.isalpha()][0]; nm=H[f'TTYPE{i}']
        if ty=='A': dt.append((nm,f'S{m}'))
        else: dt.append((nm,T[ty],(m,)) if m!=1 else (nm,T[ty]))
    a=np.dtype(dt); assert a.itemsize==int(H['NAXIS1']),(a.itemsize,H['NAXIS1'])
    d=np.fromfile(f,dtype=a,count=int(H['NAXIS2'])); return d
if __name__=='__main__':
    import sys; d=read(sys.argv[1]); print(len(d)); print([n for n in d.dtype.names])
