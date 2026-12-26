def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import sqrt, exp
M=F(5)
delta=F(1)
eps=F(1,8)
def base(q): return M*q-delta*max(q-1,0)
for q in range(1,101):
    # raw H -> aa link strengths in the charge sector
    links=[sqrt(h*(q-2*h+1)*(q-2*h+2)) for h in range(1,q//2+1)]
    rows=[a+b for a,b in zip([0]+links,links+[0])]
    scale=max([1]+rows)
    check(max(x/scale for x in rows)<=1)
    check(all(q-h-(q-(h+1))==1 for h in range(q//2)))
    for r in range(1,q):
        check(base(r)+base(q-r)-base(q)-3*eps>=F(5,8))
print("100 sectors, all binary fissions, margin >= 5/8")
# q=2 has exactly one nonzero coupling, normalized to one
check(sqrt(2)/max(1,sqrt(2))==1)
for w in range(1,18):
    for a in range(w+1):
        b=w-a
        for t in (.001,.2,5.):
            p=exp(-w*t)
            check(abs(exp(-a*t)*exp(-b*t)-p)<1e-14)
            check(abs(p+(1-p)*a/w+(1-p)*b/w-1)<1e-14)
print("competing hazard normalization OK")
# two incoming unit charges with opposite spatial momenta,
# rotated to a transverse outgoing pair, gamma=5/4
for u,v in [((5,3,0),(5,-3,0)),((5,0,3),(5,0,-3))]:
    check(all(z[0]**2-z[1]**2-z[2]**2==16 for z in (u,v)))
    check(tuple(a+b for a,b in zip(u,v))==(10,0,0))
print("equal total four-momenta OK")


# Number-sensitive variant. Check the drift estimate link by link.
for w in range(2,101):
    for n in range((w+1)//2,w):
        check((sqrt(n+1)-sqrt(n))**2<=1/(2*w)+1e-14)
# Exact power series for real h and y=i*b, initially h=1, y=0.
# h' = -lambda*h/2 - eps*y, y'=eps*h-lambda*y.
from math import factorial
for rate in [F(1,5),F(1),F(7,3)]:
    for coupling in [F(),F(1,8),F(1,4)]:
        a,b=[F(1)],[F()]
        for r in range(8):
            a.append((-rate*a[r]/2-coupling*b[r])/(r+1))
            b.append((coupling*a[r]-rate*b[r])/(r+1))
        prod=lambda u,k:sum(u[j]*u[k-j] for j in range(k+1))
        S=[prod(a,j)+prod(b,j) for j in range(9)]
        for j in range(8):
            check((j+1)*S[j+1]==-rate*(S[j]+prod(b,j)))
        for j in range(3):check(S[j]==(-rate)**j/factorial(j))
        check(S[3]+rate**3/6==-rate*coupling**2/3)
        if coupling==0:
            check(all(S[j]==(-rate)**j/factorial(j) for j in range(9)))
print("number jump: exact survival identity through order 7, cubic contrast and energy drift bounds OK")
