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
