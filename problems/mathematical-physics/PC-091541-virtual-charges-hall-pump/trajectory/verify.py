"""Exact local algebra for a nonnormal insertion on a three-edge test graph."""
import sympy as s
from functools import reduce
K=lambda *m:reduce(s.kronecker_product,m)
N=s.diag(0,1)
I=s.eye(2)
l=K(N,I)
r=K(I,N)
q=r-l
A=s.eye(4)
A[0,3]=s.I/60
A[3,0]=-s.I/60
D=s.diag(1,s.Rational(121,120),1,1)
A=D*A
assert A*q==q*A and A.det()!=0
j=A*r*A.inv()
assert j!=j.H and j*q==q*j
def op(m,k):
    return K(*[m if b==k else s.eye(4) for b in range(3)])
# Virtual state on a triangle. Each edge carries a copy of the same bit at each end.
x=s.zeros(64,1)
for a in range(2):
 for b in range(2):
  for c in range(2):
   x[16*(2*c+a)+4*(2*a+b)+(2*b+c)]=1
v=(K(A,A,A)*x).applyfunc(s.expand)
J=[op(j,k) for k in range(3)]
Q=[op(q,k) for k in range(3)]
scale=s.expand((v.H*v)[0])
def mean(A):
 return s.expand((v.H*(A*v))[0])/scale
def c(A,B):
 return s.expand(mean(A*B)-mean(A)*mean(B))
for k in range(3):
 assert ((Q[k]-J[k]+J[k-1])*v).applyfunc(s.simplify)==s.zeros(64,1)
 for h in range(3):
  assert (J[k]*J[h]-J[h]*J[k]).applyfunc(s.simplify)==s.zeros(64)
  assert Q[k]*J[h]==J[h]*Q[k]
  assert c(Q[k],J[h])==c(J[k].H-J[k-1].H,J[h])
  assert c(Q[k],J[h])==c(J[h],J[k]-J[k-1])
  assert c(J[k],J[h])==c(J[h],J[k])
print('Exact charge identities passed. Virtual insertion is non-Hermitian.')
print('Mixed Ward identities and symmetry passed on all nine ordered pairs.')
# Degree six overlap estimate for the diagonal filter in the example.
eta=s.Rational(1,1000)
assert 2*6*eta < s.Rational(1,6)
assert (1+6*eta)/(1-6*eta)<s.Rational(11,10)
print('Small filter parameter checked:',eta)
