from math import isclose
for n in (.5,1.5,2,3):
    p=n/(n-1)
    for q in (.4,.8,2):
        a=1.3;x=n*a*q**(n-1)
        z=q**n*a+(n-1)*n**(-p)*x**p*a**(1-p)
        if not isclose(z,x*q):raise ArithmeticError
for i in range(1,81):
    x=i/10
    best=min(2*x,x+3)
    a=x/4 if x<=3 else x/2
    for j in range(1,401):
        u=j/100
        f=min(4*u,u+3)
        if f+x*x/(4*u)<best-1e-11:raise ArithmeticError
    if .75<a<1.5 or abs(min(4*a,a+3)+x*x/(4*a)-best)>1e-11:raise ArithmeticError
print("convex and concave characteristics, shock and missing ages verified")

# End controls: sup with n=1/2, F(a)=a. For x<1/2
# the maximizer is a=2*x in the unit window, otherwise a=1.
for j in range(1,81):
    x=j/80
    a=min(2*x,1)
    z=a-a*a/(4*x)
    if abs(z-max(t/400-(t/400)**2/(4*x) for t in range(1,401)))>1.e-12:raise ArithmeticError
    if x>1/2 and 1-1/(4*x)<z-1.e-12:raise ArithmeticError
# A nonzero initial slope can dominate outlet-only candidates.
# n=2, Z_i(y)=y, H=1, F(a)=a, x=4, optimal y=2.
if min(y/10+1+(4-y/10)**2/4 for y in range(41))!=4:raise ArithmeticError
if min(j/100+400/j for j in range(1,101))!=5:raise ArithmeticError
# A deformed clock fixing endpoints gives same present curve and
# same full-window integral, but a dated interior anchor distinguishes it.
for t in (.2,.4,.6,.8):
    a=t+.3*t*(1-t)
    y=a+a*a/2
    if abs((1+2*y)**.5-1-a)>1e-12 or abs(t-a)<.01:raise ArithmeticError
# Multiple independent kernel moments recover two interior time knots.
from fractions import Fraction as Fr
# Unit spaced knots, interior hats at ages 1 and 2; B1=1, B2=a.
def entry(k,j):
    # Integrate a^k times the rising and falling linear pieces separately.
    def moment(n,l,r):
        return Fr(r**(n+1)-l**(n+1),n+1)
    return (moment(k+1,j-1,j)-(j-1)*moment(k,j-1,j)
            +(j+1)*moment(k,j,j+1)-moment(k+1,j,j+1))
a,b,c,d=[entry(k,j) for k in (0,1) for j in (1,2)]
det=a*d-b*c
if det!=1:raise ArithmeticError
# Two measured moments with the known endpoint term removed.
M,N=Fr(7,3),Fr(11,3)
if ((d*M-b*N)/det,(a*N-c*M)/det)!=(1,Fr(4,3)):raise ArithmeticError
print("sup window, initial line, dated inversion and two-knot rank verified")

# Independent finite candidate check of the obstacle and witness formulas.
# Quarter-unit integer heights, unit time mesh. Minima and comparisons exact.
from itertools import product
def trial(sign,lo,hi,records,direct):
    n=4
    times=range(5)
    def cone(h):return min(lo*h,hi*h)
    def passes(g):
        return (all(d<=g[t]<=e for t,d,e in direct) and
                all(l<=min(g[t]+c[t] for t in c)<=u for c,l,u in records))
    curves=[]
    for rates in product(range(lo,hi+1),repeat=n):
        curve=[0]
        for v in rates:curve.append(curve[-1]+v)
        if passes(curve):curves.append(curve)
    lower=[(t,d) for t,d,e in direct]+[(t,l-c[t]) for c,l,u in records for t in c]
    G=[max(d+cone(z-t) for t,d in lower) for z in times]
    if passes(G)!=bool(curves):raise ArithmeticError("feasibility")
    if not curves:return False
    top=[]
    for z in times:
        caps=[e-cone(t-z) for t,d,e in direct]
        for c,l,u in records:
            caps.append(max(u-c[t]-cone(t-z) for t in c if G[t]+c[t]<=u))
        top.append(min(caps))
        if (G[z],top[z])!=(min(q[z] for q in curves),max(q[z] for q in curves)):
            raise ArithmeticError("point")
        for pin in range(G[z],top[z]+1):
            if not passes([max(G[t],pin+cone(t-z)) for t in times]):
                raise ArithmeticError("witness")
    for x in times:
        for y in range(x+1,n+1):
            expected=sorted(set(q[y]-q[x] for q in curves))
            if expected!=list(range(max(lo*(y-x),G[y]-top[x]),min(hi*(y-x),top[y]-G[x])+1)):
                raise ArithmeticError("increment")
    return True
for sign in (1,-1):
    lo,hi=sorted((sign,3*sign))
    yes=no=0
    for i,j,k in product(range(-2,3),range(-2,3),range(3)):
        obs=[]
        for factor,noise in [(1,i),(2,j)]:
            # Positions have x^2=12*factor for n=2 and x=1/factor
            # for n=1/2. Every signed cost is integral in quarter units.
            c=({t:Fr(12*factor,t) for t in range(1,5)} if sign==1 else
               {t:Fr(t*t*factor) for t in range(5)})
            if any(v.denominator!=1 for v in c.values()):raise ArithmeticError
            c={t:int(v) for t,v in c.items()}
            base=min(2*sign*t+c[t] for t in c)+noise
            obs.append((c,base,base+k))
        ok=trial(sign,lo,hi,obs,[(0,0,0),(4,8*sign-1,8*sign+1)])
        if ok:yes+=1
        else:no+=1
    if not yes*no:raise ArithmeticError
    print("signed branch, feasible, rejected, all point and increment checks",sign,yes,no)
