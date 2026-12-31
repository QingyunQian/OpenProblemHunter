"""Independent checks of the direct sum and scalar normalizations."""
from itertools import product
from fractions import Fraction as Q
import mpmath as mp
mp.mp.dps=48
# Boundary of a 4-simplex and subdivisions by a path
for n in range(5,13):
    edges=[(i,j) for i in range(5) for j in range(i)]+[(i-1,i) for i in range(5,n)]
    states=[z for z in product((0,1), repeat=n) if all(z[i]==z[j] for i,j in edges)]
    assert states==[(0,)*n,(1,)*n]
print("Connected color constraints and both projector labels OK")
for n in range(1,101):
    # Hemisphere parity multiplicity difference at angular momentum n-1
    ell=n-1
    assert (ell+1)*(ell+2)*(ell+3)//6-ell*(ell+1)*(ell+2)//6 == n*(n+1)//2
    # Sum of log(n) coefficients from the n(n+1) eigenvalues
    assert n*(n+1)//2+(n-1)*n//2==n*n
print("S3 boundary spectrum multiplicity cross-check OK")
# Boundary determinant zeta, differentiated numerically
a=-mp.diff(mp.zeta,-2)/2
b=mp.zeta(3)/(8*mp.pi**2)
assert abs(a-b)<mp.mpf("1e-44")
print("Elementary difference",mp.nstr(a,20))
print("UV minus IR",mp.nstr(a-mp.log(2),20))
assert Q(3,2)/(8*3**2)<Q(1,2)
for x in [mp.mpf("1.e-4"),mp.mpf("1"),mp.mpf("10")]:
    v=2*mp.pi**2*x**3
    print("dimensionless radius",mp.nstr(x,5),"label factor",mp.nstr(1+mp.exp(-v),22))
