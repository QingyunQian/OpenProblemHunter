# SPDX-License-Identifier: Apache-2.0
from sympy import Matrix, Rational as Q, I, eye, zeros, kronecker_product as K
s=[Matrix([[0,1],[1,0]]),Matrix([[0,-I],[I,0]]),Matrix([[1,0],[0,-1]])]
alpha=[zeros(2).row_join(a).col_join(a.row_join(zeros(2))) for a in s]
def dot(v,a):
    return sum((u*x for u,x in zip(v,a)),zeros(*a[0].shape))
def packet(v,b):
    B=eye(2).col_join(dot(v,s)*b)
    norm=1+sum(x**2 for x in v)*b*b.conjugate()
    norm=norm.expand()
    assert (B.H*B-eye(2)*norm).expand()==zeros(2)
    return B,norm,[(B.H*a*B/norm).expand() for a in alpha]
def mean(x,A):
    return (x.H*A*x)[0].expand()

spin=Matrix([0,1,-1,0])
F,f,U=packet([1,0,0],Q(1,20)+I/13)
G,g,W=packet([0,1,0],Q(1,21)+I/10)
psi=K(F,G)*spin
def test(v):
    M=eye(2)-dot(v,W)
    R=eye(4)-dot(v,alpha)
    assert (G.H*R*G-M*g).expand()==zeros(2)
    def cond(A):
        return mean(spin,K(A,M))/mean(spin,K(eye(2),M))
    out=[cond(A) for A in U]
    direct=[mean(psi,K(a,R))/mean(psi,K(eye(4),R)) for a in alpha]
    assert out==direct
    assert sum(t**2 for t in out)<1
    return out
o=test([0,0,0])
p=test([Q(1,7),0,0])
assert p!=o
print("singlet, flat normal",o)
print("singlet, tilted normal",p)
# Exact leading stationary momentum for velocity 3/5 and mass 1.
A,a,L=packet([1,0,0],Q(1,3))
assert L==[Q(3,5)*eye(2),zeros(2),zeros(2)]
print("spin compression, nonconstant conditional response, leading velocity verified")
