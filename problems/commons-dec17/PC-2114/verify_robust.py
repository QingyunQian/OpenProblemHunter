"""Exact constants and tetrahedron inversion for PC-2114. Python 3.10+."""
from itertools import product
from fractions import Fraction as Q

def verify():
    t=Q(1,50)
    radius=Q(1,2500)
    a=Q(3,4)*t+radius
    b=Q(1,2)*t+radius
    x=Q(1241,10000)
    y=Q(102,1000)
    assert x*x>a and y*y>b
    # 4 p*(1-p*) = 12 sqrt(2) - 16 > 0.97
    assert 2*12**2>(16+Q(97,100))**2
    c1=Q(97,100)*(1-2*x-2*y)
    c2=1-t*t
    assert c1>Q(53,100) and c2==Q(2499,2500)
    assert 2*Q(53,100)-c2==Q(151,2500)
    print("Bell error upper",a,"bit error upper",b)
    print("C1 strictly above",c1,"C2 at most",c2)
    print("advantage strictly above",2*c1-c2)
    # Bloch vectors u/sqrt(3). The dual D has eigenvalues 2 and -1.
    tet=[u for u in product((-1,1),repeat=3) if u[0]*u[1]*u[2]==1]
    assert len(tet)==4 and all(sum(u[k] for u in tet)==0 for k in range(3))
    for u,v in product(tet,repeat=2):
        overlap=(1+Q(sum(a*b for a,b in zip(u,v)),3))/2
        assert (3*overlap-1)/2==(u==v)
    bulk=2*radius/t
    assert bulk==Q(1,25)
    f2=(9*bulk)**2/2
    assert f2==Q(81,1250) and Q(3,4)*f2<Q(1,16)
    print("tetrahedron dual PASS, squared Frobenius bound",f2)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    verify()
