"""Check the uniform radius ingredients against the terminating Racah sum.
All scalar tests use exact rational arithmetic."""
from fractions import Fraction as F
from math import comb
import sympy as s
l,D=s.symbols('l D')
def U(i): return (i+1)/(2*i+1)*(1-i*(i+2)/D)
def L(i): return i/(2*i+1)*(1-(i*i-1)/D)
y=l*(l+1)/D
p=(L(l)*U(l-1)+U(l)*L(l+1)+y*y-s.Rational(1,3)-2*y/D)/(s.Rational(2,3)*(1-3/D))
q=l*(l+1)*(-D+3*l*(l+1)-3)**2/(D*(D-3)*(2*l-1)*(2*l+3))
assert s.cancel(p-q)==0
print('symbolic diagonal coefficient',s.factor(p))
def check(N,t):
    D=N*(N+2)
    def a(i,k):
        r=F(1)
        v=r
        for h in range(min(i,k)):
            r *= F(-(i-h)*(i+h+1)*(k-h)*(k+h+1),(h+1)**2*(N-h)*(N+h+2))
            v+=r
        return v
    row=[[a(i,k) for k in range(N+1)] for i in range(t+1)]
    for i in range(1,t+1):
        di=i*(i+1)
        lhs=[sum((2*k+1)*row[i][k]**2*row[j][k] for k in range(N+1))/(N+1)**2 for j in (1,2)]
        assert lhs==[F(di,D*(2*i+1)),F(di*(-D+3*di-3)**2,D*(D-3)*(2*i-1)*(2*i+3)*(2*i+1))]
        for k in range(1,N+1):
            x=F(k*(k+1),D)
            z=min(x,1-x)
            b=row[i][k]*(-1 if x>F(1,2) and i%2 else 1)
            assert 1-b*b>=F(3,2*(2*i+1))*z
            assert 0<=1-b<=3*t*(t+1)*z
            if i<t:
                assert row[1][k]*row[i][k]==(i*(D-i*i+1)*row[i-1][k]+di*(2*i+1)*row[i][k]+(i+1)*(D-i*(i+2))*row[i+1][k])/(D*(2*i+1))
    print(N,t,'ok')
for N in (8,9,10,17,23,32,57,110,321): check(N,min(N-1,25))
check(70,7)
