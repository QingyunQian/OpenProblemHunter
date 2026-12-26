# SPDX-License-Identifier: Apache-2.0
"""Check the unrescaled gravitational recurrence against the spin coupling."""
import sympy as s
K,z=s.symbols("K z")
I=s.I
xi=(-1+I)*s.sqrt(2)/4
D=s.diag(K-2,K+4,K+6,K+4,K-2)
r=s.sqrt(4*K)
# Rows h--,g-,f,g+,h++ in the complex convention of B.58
D[0,1]=4*s.conjugate(xi)*r
D[1,0]=(4*K-8)*xi/r
D[1,2]=3*s.conjugate(xi)*r
D[2,1]=2*xi*r
D[2,3]=2*s.conjugate(xi)*r
D[3,2]=3*xi*r
D[3,4]=(4*K-8)*s.conjugate(xi)/r
D[4,3]=4*xi*r
print("edge products")
for i in range(4):
    j=i-2
    assert D[i,i]==K+6-2*j*j
    target=(K-j*(j+1))*(6-j*(j+1))
    assert s.simplify(D[i,i+1]*D[i+1,i]-target)==0
    print(j,s.factor(target))
for k in range(10):
    p=min(2,k)
    Q=D[2-p:3+p,2-p:3+p].subs(K,k*(k+1))
    # characteristic polynomial using the actual tridiagonal entries
    old,new=1,z-Q[0,0]
    for i in range(1,Q.rows):
        old,new=new,s.expand((z-Q[i,i])*new-Q[i,i-1]*Q[i-1,i]*old)
    spins=list(range(abs(k-2),k+3))
    assert s.expand(new-s.prod(z-j*(j+1) for j in spins))==0
    print("k",k,"weights",*[j+1 for j in spins])
