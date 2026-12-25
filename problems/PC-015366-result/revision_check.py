from fractions import Fraction as F
# In one pure Gaussian with Var Q=a, the real noise correction is
# (a-1+1/(4a))/2 and P variance is 1/(4a).
for j in range(1,65):
    a=F(j,16)
    I=1/a
    drift=-F(1,2)+I/4-(a-1+I/4)/2
    if drift!=(1/(4*a)-a)/2: raise ArithmeticError
# Finite-direction frame in canonical order. Test projection to
# the symmetric anti-commuting tangent and the exact descent identity.
def tr(a):return sum(a[j][j] for j in range(len(a)))
def mm(a,b): return [[sum(x*y for x,y in zip(r,c))for c in zip(*b)]for r in a]
def add(a,b,t):return [[i+t*j for i,j in zip(x,y)]for x,y in zip(a,b)]
J=[[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]]
M=[[4,0,1,1],[0,2,0,-1],[1,0,3,1],[1,-1,1,5]]
H=[[F(x,2) for x in row]for row in add(M,mm(mm(J,M),J),1)]
if any(any(row)for row in add(mm(H,J),mm(J,H),1)):raise ArithmeticError
if tr(mm(H,M))!=tr(mm(H,H)) or not tr(mm(H,H))>0:raise ArithmeticError
# dyadic-state example, finite partial sums
for n in (1,8,64,512):
    entropy=sum(F(k,2**k) for k in range(1,n+1))
    if entropy!=2-F(n+2,2**n):raise ArithmeticError
print("Gaussian cancellation, symplectic tangent identity and heavy-tail weights passed")
