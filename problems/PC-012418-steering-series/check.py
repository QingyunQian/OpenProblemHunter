"""Finite supporting tests, Python 3.12, exact arithmetic."""
from fractions import Fraction as Q
from math import comb
from itertools import product


def r(j,k):
    return Q(1+2*j*k,2**j)+Q(4*k,4**j)


def bern(t,x,y):
    def p(k,u):
        return comb(t,k)*u**k*(1-u)**(t-k)
    return sum(Q(max(i,j),t)*p(i,x)*p(j,y)
               for i,j in product(range(t+1),repeat=2))


cases = 0
for t in (1,2,4,8):
    for x,y in product([Q(i,6) for i in range(7)],repeat=2):
        err = bern(t,x,y)-max(x,y)
        assert err >= 0 and 4*t*err**2 <= 2
        cases += 1
print("two-coordinate Bernstein checks", cases)

# One angle on each side. Integrate Laurent updates for a product payoff
# f=(1+cos x)(1+cos y)/4 and independently via the arcsine moments.
def mul(a,b):
    z = {}
    for i,c in a.items():
        for k,d in b.items():
            z[i+k] = z.get(i+k,0)+c*d
    return z


def moment(h):
    return Q(comb(2*h,h),4**h)


def expect(f,off):
    return sum(c*moment(k+off) for k,c in f.items())


p = q = u = v = {0:Q(1)}
w = {-1:Q(1,4),0:Q(1,2),1:Q(1,4)}
eta = Q(1,2)
for step in range(4):
    a = mul(p,w)[0]/p[0]
    b = mul(q,w)[0]/q[0]
    assert a == expect(u,1)/expect(u,0)
    assert b == expect(v,1)/expect(v,0)
    assert 0<a<1 and 0<b<1
    for sign,other in ((1,b),(-1,a)):
        factor = {i:sign*eta*other*c for i,c in w.items()}
        factor[0] += 1
        if sign==1:
            p = mul(p,factor)
            u = mul(u,{0:Q(1),1:eta*other})
        else:
            q = mul(q,factor)
            v = mul(v,{0:Q(1),1:-eta*other})
    assert p[0] == expect(u,0)>0 and q[0] == expect(v,0)>0
print("Laurent and arcsine agreement", step+1)

# Three Pauli bases on a Bell state. 1/sqrt(3)<3/5.
assert Q(1,3)<Q(3,5)**2 and (1-Q(3,5))/8==Q(1,20)
for j in range(1,31):
    err = r(j,32)+r(j,4)+Q(1,2**j)
    if err<Q(1,20):
        print("guaranteed Bell sign by level", j, "combined error", err)
        break
else:
    raise AssertionError
