from math import comb, exp
import numpy as np
delta=.5
def law(P,delta):
    n=len(P)
    for A in range(1<<n):
        parents=0
        for i,x in enumerate(P):
            if A>>i&1:
                parents|=x
        if parents&~A: continue
        m=(A&~parents).bit_count()
        r=A.bit_count()
        yield P+(A,), (2**(r-m)+1j*delta*(1 if m==1 else 0))/(2**n+1j*n*delta)
rows={(): (1.,1.)}
for n in range(6):
    children={}
    for P,(amp,prob) in rows.items():
        c=dict(law(P,delta))
        p=dict(law(P,0))
        assert abs(sum(c.values())-1)<1e-12
        assert sum(abs(c[Q]-p[Q]) for Q in c)<=2*n*delta/2**n+1e-12
        for Q,z in c.items(): children[Q]=(amp*z,prob*p[Q].real)
    rows=children
    print(n+1,len(rows),'TV',sum(abs(z) for z,p in rows.values()))
    assert abs(sum(z for z,p in rows.values())-1)<1e-12
    a=np.zeros(n+2,complex)
    b=np.zeros(n+2)
    for P,(z,p) in rows.items():
        a[P.count(0)]+=z
        b[P.count(0)]+=p
    D=np.outer(a,a.conj())+np.diag(b)-np.outer(b,b)
    assert np.linalg.eigvalsh(D).min()>-1e-12
    assert abs(D.sum()-1)<1e-12
    assert abs(a[1]-np.prod([1-1/(2**i+1j*i*delta) for i in range(1,n+1)]))<1e-12
N=56
z=np.prod([1-1/(2**i+1j*i*delta) for i in range(1,N)])
p=np.prod([1-2.**(-i) for i in range(1,N)])
print('unique minimum amplitude',z,'reference probability',p)
print('off diagonal',z*(1-z).conjugate()-p*(1-p))
print('analytic truncation bound for product (excludes rounding)',2**(1-N)*exp(1))
