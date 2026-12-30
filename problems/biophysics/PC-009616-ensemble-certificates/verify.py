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

import numpy as np
from scipy.optimize import linprog
# LPs propose certificates. Rational tests below are authoritative.
grid=np.arange(-2000,2001)
x=grid/2000
G=np.vstack([np.ones(len(x)),x]+[(1-b*x)**-3 for b in (.2,32/121,16/41)])
b=np.array(data,float)[1:]
H=G[1:]
def rat(f):
    return Q(int(round(float(f)*10**10)),10**10)
def test(level,target,side):
    tol=1/level
    # Exclude t=0 when testing the lower bound from the right.
    score=((x<=0) if target=='left' else (np.abs(np.abs(x)-.5)>.125)).astype(float)
    y=score*side
    def lp(e):
        return linprog(-y,A_ub=np.vstack([H,-H]),b_ub=np.r_[b+e,-b+e],A_eq=G[:1],b_eq=[1.],method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    sol=lp(tol-1.e-8)
    assert sol.success
    masses={Q(int(grid[j]),2000):rat(sol.x[j]) for j in np.where(sol.x>1.e-10)[0]}
    tot=sum(masses.values())
    masses={u:w/tot for u,w in masses.items()}
    assert all(w>=0 for w in masses.values())
    assert all(abs(sum(w*f.subs(t,u) for u,w in masses.items())-z)<=Q(1,level) for f,z in zip(h,data))
    feasible=sum(w for u,w in masses.items() if bool(u<=0 if target=='left' else abs(abs(u)-Q(1,2))>Q(1,8)))
    print('witness',level,target,side,float(feasible),masses)
    if target=='tail' and feasible==1:return
    sol=lp(tol)
    assert sol.success
    d=-sol.ineqlin.marginals
    c=s.Matrix([rat(-sol.eqlin.marginals[0])]+[rat(z) for z in d[:4]-d[4:]])
    # Upper certificate for signed observable on overlapping closed halves.
    if target=='left':
        sections=[(-1,0,side),(0,1,0)]
    else:
        r=[-1,-Q(5,8),-Q(3,8),Q(3,8),Q(5,8),1]
        sections=[(u,w,1-j%2) for j,(u,w) in enumerate(zip(r,r[1:]))]
    def ok(f,a,b,depth=12):
        if positive(f,a,b):return True
        if not depth or f.subs(t,(a+b)/s.Integer(2))<0:return False
        mid=(a+b)/s.Integer(2)
        return ok(f,a,mid,depth-1) and ok(f,mid,b,depth-1)
    for shift in (Q(1,10000),Q(1,1000),Q(1,100)):
        if all(ok(poly(c)+(shift-vv)*den,l,r) for l,r,vv in sections):break
    else:raise ArithmeticError('dual')
    bound=(c.dot(s.Matrix(data))+shift+sum(abs(w) for w in c[1:])/level)*side
    print('outer',level,target,side,float(bound),'coefficients',list(c),'offset',shift)
    assert side*(bound-feasible)>=0
for lev in (10000,1000):
    test(lev,'left',-1)
    test(lev,'left',1)
    test(lev,'tail',1)
