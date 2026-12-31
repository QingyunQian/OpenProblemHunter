"""Exact one-variable certificate for the rank and curvature bounds."""
from sympy import (symbols, Rational as Q, Poly, expand, factor, rem)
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
assert expand(f.diff(s)-30*g)==0 and expand(F-f-D*y-Q(75,2)*y**2)==0
assert Poly(g,s).count_roots(-10,10)==1 and g.subs(s,lo)<0<g.subs(s,hi)
# Outside [-10,10] the leading term dominates.
def pos(h):
 t=rem(expand(h),g,s)
 low=sum(v*(lo if v>=0 else hi)**i for (i,),v in Poly(t,s).terms())
 assert low>0, (t,low)
for u in [W,Q(11,5)-f,s-Q(31,50),Q(63,100)-s,
          4*W-s*s/3, f.diff(s,2)/2-150, D-16,
          A-Q(29,10)*s, (A-Q(29,10)*s)*(C-Q(29,10)*s)-E**2*W,
          Q(19,50)**2-W, Q(19,50)**2-(1-2*s)**2]:
 pos(u)
print('all sign tests passed')
# Metric upper bounds for symmetric coordinates and the tail
l=Q(31,50)
assert Q(5,4)*(1/(2*l)+6/l**3)<34
assert Q(5,4)/(2*l)<2
r=Q(1,50)
x=Q(19,50)
assert 4*x*64+12*x*x*22<137 and 22**2>32*15
assert 12*x*32+6*Q(11,5)<170 and 4*64+12*x*23<370
assert 4*x*16+4*Q(11,5)<40 and 4*23<100
assert Q(15,8)+1>Q(11,5)
t=s
assert (g.subs(s,2/(4+t))*(4+t)**3).cancel().expand()==-8*(8*t**3+4*t**2+2*t+3)
assert Q(29,10)-137*r-170*r**2-370*r**3-40*r**4-100*r**5-3*r**6>Q(1,12)
print('metric and normalized quartic tail bounds passed')
