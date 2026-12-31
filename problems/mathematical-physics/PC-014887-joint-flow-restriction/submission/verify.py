"""Exact checks of determinant, unit characters and box estimates."""
from fractions import Fraction as Q
import sympy as s
a,b,c,d=s.symbols('a b c d')
p=s.Matrix([a+c,b+d,(a*a+b*b)/2,(c*c+d*d)/2])
jac=s.factor(p.jacobian([a,b,c,d]).det())
assert s.expand(jac**2-(a*d-b*c)**2)==0
print("Momentum-energy Jacobian:",jac)
for m in range(-5,6):
    for t in (s.Rational(6,17),s.Rational(3,5)):
        l,r=t+m,t-m
        for x in (l,-l):
            for y in (r,-r):
                assert s.sin(s.pi*(x+y)/2)*s.sin(s.pi*(x-y)/2)==0
print('Constant-mode spectral lines and all sign choices PASS')
# Integer positive cells M,L with M=max, M*(1+M-L)<=X.
for X in (81,625,4096,14641,65536):
    totals=[0]*4
    for M in range(1,X+1):
        for L in range(max(1,M+1-X//M),M+1):
            totals[0]+=M*L
            totals[1]+=M*s.integer_nthroot(L,2)[0]
            totals[2]+=s.integer_nthroot(M*L,2)[0]
            if 10*L<=X:totals[3]+=M*L
    u,v,w,z=totals
    assert u<=2*X**3 and v**2<=4*X**5 and w<=2*X**2
    print(X,'normalized cubic count, sqrt-weighted count, low-band weight',*(round(float(Q(t,X**i)),6) for t,i in [(u,3),(w,2),(z,3)]))
print('PASS (illustrative finite tests only)')
