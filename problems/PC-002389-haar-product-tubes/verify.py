if not __debug__:
    raise SystemExit("Enable assertions")
from math import isqrt
for D in range(2,65):
    for r in range(D*D):
        k=isqrt(r)+1
        assert (k-1)**2<=r<k*k<=D*D and D-k+1>0
for n in (20,32,48,64,96):
    D=2**(n//2)
    p=n**3
    r=D*p//(16*n**2)
    k=isqrt(r)+1
    exponent=(2*n+1)*n*r+D+1-(p-n)*(D-k+1)
    assert 2*exponent<=-D*p and r<D**2
    print(n,r,k,exponent)
