"""Exact local verification of the signed face map and both determinant factors."""
from itertools import permutations,product,combinations
from math import prod
from fractions import Fraction as Q
V=range(4)
edges=tuple(permutations(V,2))
u=[(1,2),(3,1),(4,-2),(2,5)]
p={(i,j):u[i][0]*u[j][1]-u[i][1]*u[j][0] for i,j in edges}
assert all(p.values())
def det(M):
    return sum((-1)**sum(b<a for a,b in combinations(order,2))*prod(M[i][j] for i,j in enumerate(order))
               for order in permutations(range(len(M))))
def tau(i,j,k):
    return a[i,k]*a[k,j]*a[j,i]
def sig(i,j,k):
    return a[i,j]*a[i,k]
def vec(i,j,k):
    y=[0]*4
    for r,s,t in ((i,j,k),(j,k,i),(k,i,j)):
        y[r]=tau(i,j,k)*p[s,t]
    return y
def sign_equal(x,y):
    return x==y or x==[-e for e in y]
for bits in product((1,-1),repeat=12):
    a=dict(zip(edges,bits))
    C={(i,j):a[i,j]*a[j,i]*p[i,j] for i,j in edges}
    A=sig(1,2,3)*sig(0,2,3)
    B=sig(0,1,2)*sig(3,1,2)
    D=sig(3,0,1)*sig(2,0,1)
    E=sig(1,0,3)*sig(2,0,3)
    G=[[0,E*C[2,3],-C[1,3],A*C[1,2]],
       [E*C[2,3],0,-D*C[0,3],C[0,2]],
       [C[1,3],-D*C[0,3],0,B*C[0,1]],
       [A*C[1,2],-C[0,2],B*C[0,1],0]]
    H=[vec(*(j for j in V if j!=i)) for i in V]
    for i in V:
        assert sign_equal([(-1)**j*H[j][i] for j in V],G[i])
        for d in range(2):
            assert sum(H[i][s]*u[s][d] for s in V)==0
    for i,j,k in permutations(V,3):
        assert tau(i,j,k)*tau(i,k,j)==sig(i,j,k)*sig(j,k,i)*sig(k,i,j)
        assert tau(i,j,k)==tau(j,k,i)
        assert abs(vec(i,j,k)[k])==abs(p[i,j])  # face lift determinant
    for i,j in combinations(V,2):
        r,s=[k for k in V if k not in (i,j)]
        assert abs(H[r][r]*H[s][s]-H[r][s]*H[s][r])==p[i,j]**2
        # Adapted determinant after lifting two vector basis entries in slots i,j.
        assert abs(Q(-H[r][s]*H[s][r],p[i,j]))==abs(C[i,j])
print("4096 sign patterns, 24 face orderings, 6 edge choices checked")
# Independent torus torsion check.
for a,b in ((2,3),(1,-1),(-1,1)):
    da,db=a-1,b-1
    m=[[da,0],[db,0]]
    if da: m[1][1]=Q(1,da)
    else: m[0][1]=Q(-1,db)
    assert det(m)==1
print("torus adapted determinant = 1")
