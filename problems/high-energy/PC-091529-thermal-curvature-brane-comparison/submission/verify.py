"""Independent symbolic tests including the exact constant-curvature vacuum family."""
import sympy as s
v,G,L,L0,k,al=s.symbols('v G L L0 k alpha',positive=True)
N,h=(s.Function(x)(v) for x in ('N','h'))
d=lambda x:s.diff(x,v)
U=v*s.sqrt(h)
Vdot=U/N
Udot=d(U)*Vdot
assert s.simplify(2*Udot-d(v**2*h)/N)==0
assert s.simplify(2*Udot-d(v**2*h/N)-v**2*h*d(N)/N**2)==0
assert s.simplify(U* v /Vdot-d(v**2*N/2)+v**2*d(N)/2)==0
print('Both integrations by parts passed')
M=v**4/L0**2+k*v**2+al*k**2
S=(v**3+6*al*k*v)/(4*G)
T=L*(4*v/L0**2+2*k/v)/(4*s.pi*(1+2*al*k/v**2))
assert s.simplify(3*L*d(M)/(16*s.pi*G)-T*d(S))==0
dv=-s.diff(T,k)/d(T)
slope=s.simplify((s.diff(S,k)+d(S)*dv).subs(k,0))
thermal=T.subs(k,0)
D=L*v**2/2-4*s.pi*thermal*al*v
assert s.simplify(slope+6*d(D)/(16*s.pi*G*d(thermal)))==0
print('Independent Wald-entropy slope at fixed temperature:',s.factor(slope))
print('Reference curvature term:',s.factor(D))
from fractions import Fraction as Q
for x in (Q(-7,36),Q(0),Q(9,100),Q(1,8)):
    assert Q(1,2)-4*x>=0
    print('coupling',x,'reference coefficient',Q(1,2)-4*x)
print('PASS')
