"""Exact one-variable certificate for the rank and curvature bounds."""
from sympy import (symbols, Rational as Q, Poly, diff, expand, factor,
                   rem, Matrix, simplify)
s,y = symbols('s y')
W = s**2/4-(1-2*s)**2
F = 1+30*((1-s)**4+6*(1-s)**2*y+y*y)+105*(1-2*s)**4+120*(W-y/4)**2
D = expand(F.diff(y).subs(y,0))
f = F.subs(y,0)
g = 453*s**3-708*s**2+368*s-64
print('s derivative',factor(f.diff(s)))
print('d^2 coefficient',D,'global minimum',D.subs(s,-D.coeff(s)/(2*D.coeff(s,2))))
print('g real roots',Poly(g,s).count_roots(-10,10))
print('f second derivative',factor(f.diff(s,2)))
# Use w=(e_1-e_2)/sqrt(2) and its imaginary multiple.
# v=(a+ib)e_0+sqrt(s)|+>^4, sqrt(s)*a=2(1-2s), sqrt(s)*b=2 sqrt(W).
# v_j=(R_j+i B_j sqrt(W))/sqrt(s).
R = [2*(1-2*s)+s/4]+[s/4]*15
B = [2]+[0]*15
# represent real x=x0 or x0*sqrt(W), real p=p0 or p0*sqrt(W)
# use four cases to avoid radicals. L=(e1-e2) P v in complex coordinates
d = [0,1,-1]+[0]*13
A=0; C=0; E=0
for a in range(16):
 for b in range(16):
  sign = [(-1)**((j&b).bit_count()) for j in range(16)]
  odd = (a&b).bit_count()%2
  x2 = 1 if (a,b)==(0,0) else (1-s)**2 if min(a,b)==0 else W if odd else (1-2*s)**2
  lr=sum(sign[j]*d[j^a]*R[j] for j in range(16))
  li=sum(sign[j]*d[j^a]*B[j] for j in range(16))
  if odd: rr,ii,ri=li**2*W,lr**2,-li*lr
  else: rr,ii,ri=lr**2,li**2*W,lr*li
  u=0 if odd else Q(sum(sign[j]*d[j]*d[j^a] for j in range(16)),2)
  x=1 if (a,b)==(0,0) else (1-s) if min(a,b)==0 else 1-2*s
  A += 12*x2*rr+4*s*x**3*u
  C += 12*x2*ii+4*s*x**3*u
  E += 12*x2*ri
A=rem(A-4*s*f,g,s); C=rem(C-4*s*f,g,s); E=rem(E,g,s)
print('s times real, imaginary and mixed (last divided by sqrt(W))',A,C,E)
lo,hi=Q(6225430,10**7),Q(6225439,10**7)
print('bracket',lo,hi,g.subs(s,lo),g.subs(s,hi))
print('diag and determinant at threshold', A-3*s,rem((A-Q(29,10)*s)*(C-Q(29,10)*s)-E**2*W,g,s))
