if not __debug__:
    raise SystemExit("Enable assertions")
from math import sqrt,pi
from itertools import permutations
from fractions import Fraction as F
def bh(M,Q,J):
    a=J/M
    d=sqrt(M*M-Q*Q-a*a)
    R=M+d
    D=R*R+a*a
    return pi*D,d/(2*pi*D),R*Q/D,a/D
for x in [(2.,.8,1.5),(5.,-3.,2.),(1.,0.,.99)]:
    s,T,p,w=bh(*x)
    assert abs(bh(x[0]*3,x[1]*3,x[2]*9)[0]/s-9)<1e-10
    for j,m in enumerate([1,-p,-w]):
        a,b=list(x),list(x)
        a[j]+=1e-6
        b[j]-=1e-6
        assert abs((bh(*a)[0]-bh(*b)[0])*T/2e-6-m)<1e-7
print('nine first-law derivatives and three weighted dilations')
assert bh(1,0,0)[0]<bh(3,3,0)[0]
spec=[F(a*b,60) for a in [5,3,2]for b in [5,1]]
assert sum(spec)==1
for g in [1,2]:
    err=min(sum(p[2*g:])for p in permutations(spec))
    assert err==sum(sorted(spec)[:2*(3-g)])
    print('ground rank and optimal error',g,err)

# Integer square certificate for extremal endpoint budgets, in units of pi.
for q,j in [(3,0),(0,3),(2,3),(1,2)]:
    r=q**4+4*j*j
    for cost in range(-3,12):
        assert (cost<=0 or cost**2<=r)==(sqrt(r)>=cost)
print("60 endpoint comparisons, including nonpositive residual costs")
