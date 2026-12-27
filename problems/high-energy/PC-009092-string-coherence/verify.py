"""Finite checks of color contractions, dynamics and witness."""
from itertools import permutations, product
from fractions import Fraction as F
from math import comb
if not __debug__: raise RuntimeError("assertions required")
I=range(3)
basis=[]
for p in permutations(I):
    sign=(-1)**sum(p[i]>p[j] for i in I for j in I if i<j)
    for s in product([-1,1],repeat=3):
        if sign*s[0]*s[1]*s[2]==1:
            basis.append([[s[i]*int(p[i]==j) for j in I] for i in I])
assert len(basis)==24
# This finite subgroup has the Haar fundamental second moment.
for a,b,i,j in product(I,repeat=4):
    assert sum(U[a][b]*U[i][j] for U in basis)==8*(a==i and b==j)
# Link screening, summed explicitly on both sides.
def mul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in I) for j in I] for i in I]
trials=0
for L,R in zip(basis,reversed(basis)):
    V=[mul(mul(L,U),R) for U in basis]
    for a,b,i,j in product(I,repeat=4):
        assert sum(V[h][a][b]*U[i][j] for h,U in enumerate(basis))==8*L[a][i]*R[j][b]
        trials+=1
    for U in basis:
        assert mul(list(zip(*U)),mul(U,R))==R
# Divide amplitudes by sqrt(binomial), remove (-i)^j, use u=gt.
eq=0
for m in range(2,25):
    for z in [F(1,9),F(1,3),F(1,2),F(3,4),F(1)]:
        c,s=(1-z*z)/(1+z*z),2*z/(1+z*z)
        v=[c**(m-j)*s**j for j in range(m+1)]+[F(0)]
        assert sum(comb(m,j)*v[j]**2 for j in range(m+1))==1
        for j in range(m+1):
            derivative=(j*c**(m-j+1)*s**(j-1) if j else 0)
            if j<m: derivative-=(m-j)*s**(j+1)*c**(m-j-1)
            assert derivative==j*v[j-1]-(m-j)*v[j+1]
            eq+=1
        if z==1: assert v[m]==1 and not any(v[:m])
for coh in (False,True):
    R=[[F(1,2) if i in (0,3) and j in (0,3) and (i==j or coh) else F(0)
        for i in range(4)] for j in range(4)]
    zz=sum(R[i][i]*(-1)**((i>>1)+(i%2)) for i in range(4))
    xx=sum(R[i][3-i] for i in range(4))
    assert zz==1 and zz+xx==1+int(coh)
print("PASS",trials,"color contractions,",eq,"amplitude equations, witness 2 vs 1")
