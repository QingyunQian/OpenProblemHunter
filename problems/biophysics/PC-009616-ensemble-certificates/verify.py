"""Exact rational conformation certificates on the whole continuous torsion domain."""
import sympy as s
from math import comb
t=s.symbols('t')
Q=s.Rational
r1,r2=-Q(1,2),Q(1,2)
def left(j):
    n=(j+1)//2
    return s.Matrix([-Q(n,3)-j//2,n*s.sqrt(8)/3,0])
def right(j):
    x,y,_=left(j)
    return s.Matrix([1-x,y*t,y*s.sqrt(1-t*t)])
sites=[left(j) for j in range(7)]+[right(j) for j in range(7)]
def dist(A,B):
    return s.expand((A-B).dot(A-B))
rg=s.expand(sum(dist(a,b) for a in sites for b in sites)/(2*14**2))
assert rg.diff(t)<0 and rg.diff(t,2)==0
print("Rg squared (bond units):",rg)
h=[s.Integer(1),t]
for i,j in [(1,2),(1,3),(1,1)]:
    d=dist(left(i),right(j))
    h.append((d.subs(t,0)/d)**3)
print("Normalized signatures:",h)
data=[Q(2,5)*f.subs(t,r1)+Q(3,5)*f.subs(t,r2) for f in h]
print("Synthetic moments:",data)
def vals(v):
    return [s.cancel(sum(x*f.subs(t,r) for x,f in zip(v,h))) for r in (r1,r2)]
A=s.Matrix([[f.subs(t,r) for f in h] for r in [r1,r2]]+
           [[f.diff(t).subs(t,r) for f in h] for r in [r1,r2]]+
           [[f.subs(t,0) for f in h]])
zero=A.inv()*s.Matrix([0,0,0,0,1])
step=A.inv()*s.Matrix([1,0,0,0,Q(1,2)])
assert vals(zero)==[0,0] and vals(step)==[1,0]
den=s.prod((1-b*t)**3 for b in (Q(1,5),Q(32,121),Q(16,41)))
def poly(v):
    return s.cancel(den*sum(x*f for x,f in zip(v,h)))
def positive(f,a,b):
    # Bernstein coefficients after the affine substitution t=a+(b-a)*z.
    z=s.symbols('z')
    p=s.Poly(s.cancel(f.subs(t,a+(b-a)*z)),z,domain=s.QQ)
    n=p.degree()
    return min(sum(p.nth(k)*Q(comb(j,k),comb(n,k)) for k in range(j+1)) for j in range(n+1))>0
Z,P=poly(zero),poly(step)
assert positive(s.cancel(Z/((t-r1)*(t-r2))**2),-1,1)
print("Nonnegative dual certificate with exactly two double zeros: passed")
# Continuous left-mass envelopes on both closed half intervals.
for C in [Q(i,4) for i in range(1,401)]:
    if all(positive(s.cancel((C*Z+sign*(P-v*den))/(t-r)**2),a,b)
        for sign in (-1,1) for a,b,r,v in [(-1,0,r1,1),(0,1,r2,0)]):
        break
else:
    raise RuntimeError("No envelope")
def err(v):
    return sum(abs(x) for x in v[1:])*Q(1,10**6)
low=Q(2,5)-err(step-C*zero)
high=Q(2,5)+err(step+C*zero)
print("Step constant:",C,"left mass interval [%.9f, %.9f]"%(float(low),float(high)))
# Certify the probability outside the two radius-1/8 neighborhoods.
for B in [Q(i,2) for i in range(1,401)]:
    if all(positive(B*Z-den,a,b) for a,b in [(-1,-Q(5,8)),(-Q(3,8),0),(0,Q(3,8)),(Q(5,8),1)]):
        break
else:
    raise RuntimeError("No tail certificate")
print("Tail constant:",B,"outside mass <= %.9f"%float(B*err(zero)))
print("All inequalities checked with rational arithmetic")
