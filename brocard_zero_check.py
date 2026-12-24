"""Numerical cross-check for Sparse prime intervals and sums over zeta zeros.
Run with Python 3, NumPy, SciPy and mpmath. No downloads are needed.
This is floating-point validation, not a zero-isolation certificate.
"""
import numpy as np
from scipy.special import loggamma, bernoulli
from math import factorial
from pathlib import Path
import mpmath as mp
import argparse
import csv

M = 1536
k = np.arange(1,M,dtype=float)
logk = np.log(k)
amp = k**(-0.5)
coeff = np.array([bernoulli(2*j)[2*j]/factorial(2*j) for j in range(1,21)])
def hardy(t):
    """Hardy Z via the Euler-Maclaurin sum with 20 Bernoulli terms."""
    t = np.asarray(t)
    s = .5+1j*t
    z = np.zeros_like(s)
    for a in range(0,len(t),400):
        b = min(a+400,len(t))
        z[a:b] = np.exp(-1j*t[a:b,None]*logk) @ amp
    y = s/M
    tail = M/(s-1)+.5
    for j,c in enumerate(coeff):
        tail += c*y
        y = y*((s+2*j+1)/M)*((s+2*j+2)/M)
    z += np.exp(-s*np.log(M))*tail
    theta=loggamma(.25+.5j*t).imag-.5*t*np.log(np.pi)
    return (np.exp(1j*theta)*z).real

def zeros(height=4104,step=.025):
    t=np.linspace(0.,height,round(height/step)+1)
    y=hardy(t)
    ix=np.flatnonzero(y[:-1]*y[1:]<0)
    print("Sign changes:",len(ix), flush=True)
    a,b=t[ix],t[ix+1]
    fa,fb=y[ix],y[ix+1]
    for _ in range(9):
        active=np.abs(fb)>1.e-11
        if not np.any(active): break
        c=b[active]-fb[active]*(b[active]-a[active])/(fb[active]-fa[active])
        a[active],fa[active]=b[active],fb[active]
        b[active],fb[active]=c,hardy(c)
    assert np.all((b>=t[ix]) & (b<=t[ix+1]))
    assert np.max(np.abs(fb))<1e-9
    mp.mp.dps = 28
    count=int(mp.nzeros(height))
    assert count==len(b), (count,len(b))
    for j in [1,1000,1800,2600,2700,count]:
        truth=float(mp.im(mp.zetazero(j)))
        print("Zero",j,b[j-1],"difference",b[j-1]-truth)
        assert abs(b[j-1]-truth)<2e-10
    return b

def lam_table(top):
    sieve=np.ones(top+1,dtype=bool)
    sieve[:2]=False
    for a in range(2,int(np.sqrt(top))+1):
        if sieve[a]:sieve[a*a::a]=False
    p=np.flatnonzero(sieve)
    pp=np.zeros_like(sieve,dtype=float)
    pp[p]=np.log(p)
    for a in p[p<=int(np.sqrt(top))]:
        t=int(a)**2
        while t<=top:
            pp[t]=np.log(a)
            t*=int(a)
    ab=np.flatnonzero(pp)
    return p,ab,pp[ab]/np.sqrt(ab)

def compute(zz):
    inv=np.pi/2
    p,powers,weights=lam_table(6000000)
    def sharp(n):
        t=zz[:np.searchsorted(zz,inv*n,side="right")]
        return 2*np.cos(2*np.log(n)*t).sum()/n
    hd = np.array([sharp(n) for n in range(100,2053)])
    rows=[]
    for r in range(100,2051):
        n=r+1
        h=min(.5*r,400.)
        lo,hi=r*r*np.exp(np.array([-h,h])/r)
        assert hi<=6000000
        i,j=powers.searchsorted([lo,hi])
        q=powers[i:j]
        t=r*np.log(q/(r*r))-2
        g=(2*np.sinc(t/2)+np.sinc((t-2)/2)+np.sinc((t+2)/2))/4
        vals=g*weights[i:j]
        new=.5+np.exp(1/r)+.5*np.exp(2/r)-vals.sum()
        empty=new+vals[(q>r*r)&(q<(r+2)**2)].sum()
        gam=zz[zz<=inv*r]
        z=2*np.sum((1+np.cos(2*gam/r))*np.cos(gam*(2*np.log(r)+2/r)))/r
        v,v1,v2=hd[r-100:r-97]
        A=(v+2*v1+v2)/2
        cnt=np.diff(p.searchsorted([r*r,(r+2)**2]))[0]
        gam=zz[zz<=2*n]
        fejer=2*np.sum((1-gam/(2*n))*np.cos(gam*(2*np.log(n))))/n
        rows.append((r,v,A,z,new,z-new,A-z,cnt,cnt*np.log(r)/r,empty,fejer))
    return np.array(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,help="Optional output table (new file only)")
    parser.add_argument("--compare",type=Path,help="Ten-column original or eleven-column recalculated CSV")
    args=parser.parse_args()
    g=zeros()
    data=compute(g)
    print("Rows:",len(data))
    trial=np.arange(2,46)
    prime_rows=data[np.all(data[:,0,None]%trial!=0,axis=1)]
    j=np.argmax(prime_rows[:,10])
    print("Prime roots:",len(prime_rows),"max M_2(P+1):",prime_rows[j,10],"at P =",int(prime_rows[j,0]))
    for first in (100,500,1000):
        d=data[data[:,0]>=first]
        print("From",first,"max |Z-Q|, |A-Z|:",*np.max(np.abs(d[:,5:7]),axis=0))
        j=np.argmax(d[:,10])
        print("Largest M_2(P+1):", d[j,10], "at P =", int(d[j,0]))
    if args.compare:
        ext=np.loadtxt(args.compare,delimiter=",",skiprows=1)
        assert ext.shape in ((1951,10),(1951,11))
        dif=np.abs(data[:,:ext.shape[1]]-ext).max(axis=0)
        print("Largest discrepancies by column:",dif)
        limits=[0,6e-9,6e-9,6e-9,6e-9,1e-10,6e-10,0,5.1e-6,5.1e-8]
        if ext.shape[1]==11:
            limits=[0,1e-10,1e-10,1e-10,1e-10,1e-10,1e-10,0,1e-12,1e-10,1e-10]
        assert np.all(dif<=limits)
    if args.output:
        with args.output.open("x",newline="",encoding="utf8") as f:
            writer=csv.writer(f)
            writer.writerow("P,V_P,V3_three_square_sum,Z_multiplier_sum,Pi_prime_side,Z_minus_Pi,V3_minus_Z,primes_in_cell,a_P,Pi_with_cell_emptied,M2_at_P_plus_1".split(","))
            for row in data:
                writer.writerow([int(x) if i in (0,7) else format(x,".16g") for i,x in enumerate(row)])

if __name__=="__main__":
    main()
