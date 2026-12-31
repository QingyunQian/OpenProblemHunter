"""Exact slack certificate for the analytic speed bound. No simulation."""
from fractions import Fraction as Q
import sympy as S
a,b,c,d,u,v,w=S.symbols('a b c d u v w')
x,y=S.Matrix([a,b]),S.Matrix([c,d])
H=S.Matrix([[u,v],[w,-u]])
def det(x,y): return x[0]*y[1]-x[1]*y[0]
assert S.expand(det(x,H*y)+det(H*x,y))==0
print("Traceless determinant identity OK")
pi=Q(22,7)   # strict upper bound
gap=Q(1,10**11)
eps=Q(3163,10**9)
rt2,rt10=Q(1415,1000),Q(3163,1000)
assert eps**2>gap and rt2**2>2 and rt10**2>10
assert 3*pi/2+gap < 5
h=Q(1,48)
assert h-h**3/6 > Q(1,50)
q=7*rt2+rt10
e=14+3*rt2
duh=rt10+2*rt2*50*(3*rt2+19)
assert q<14 and e<19 and duh<3300
print("Ratio, remainder, Duhamel constants <",14,19,3300)
theta=Q(11,1000)
assert (3300*eps)**2 < 2*(theta**2/2-theta**4/24)
eta=2*(h+theta)+gap
L=pi/2+2*h+gap
assert eta < Q(64,1000) and L < Q(162,100)
assert Q(253,1000)**2 > Q(64,1000)
upper=theta+(1+Q(64,1000))/2+Q(253,1000)*Q(162,100)
lower=1-theta**2/2
print("Incompatible amplitude bounds",upper,lower)
assert upper < Q(954,1000) < Q(999,1000) < lower
print("PASS for gap",gap)
