"""Integer and rational checks of the moment matrix and sector identities."""
from fractions import Fraction as F
from itertools import product
n=6
def mat(m,f):return [[f(i,j) for j in range(m)] for i in range(m)]
def adj(x):return [list(a) for a in zip(*x)]
def mul(x,y):return [[sum(a*b for a,b in zip(u,v)) for v in adj(y)] for u in x]
def shift(k):return mat(n,lambda i,j:k[i] if j==i+1 else 0)
def diag(k):return mat(len(k),lambda i,j:k[i] if i==j else 0)
def diff(x,y):return [[a-b for a,b in zip(u,v)] for u,v in zip(x,y)]
A=shift([1,2,3,2,1])
B=shift([1,2,6,2,1])
K=diag([1,4,9,9,4,1])
for c in [mul(A,adj(A)),mul(adj(A),A)]:
    d=diff(K,c)
    assert all(d[i][j]==0 if i!=j else d[i][i]>=0 for i,j in product(range(n),repeat=2))
def tr(x):return sum(x[i][i] for i in range(len(x)))
assert tr(mul(adj(B),A))==tr(K)==28
assert tr(mul(B,A))==0
print('utility',F(28,6),'NH cost',F(4*6,28))
# The selected outward rows give coefficient vector (1,2,6,2,1).
c=[0]*5
for i in range(6):
    j=i if i<3 else i-1
    c[j]+=A[j][j+1]
assert shift(c)==B
# Pair invariant for both real and imaginary tangent generators.
J=mat(n,lambda i,j:(-1)**i if i+j==5 else 0)
for x in [B,adj(B)]:
    assert mul(x,J)==[[-t for t in u]for u in mul(J,adj(x))]
assert mul(J,adj(J))==diag([1]*6)
print('pair singlet passed')
# In the high-radius sector the coefficient of the aggregate error
# is at most 4 + 8 sqrt(2)/3 < 8. Low-radius coefficient is one.
assert 2*8**2<=(3*4)**2
assert (1-F(1,4)-F(2,3))/9==F(1,108)
print('deficit',F(1,6*108**2))
