"""Independent floating point synthesis smoke tests. Python 3, no packages."""
import cmath
import math
import random

r = range(3)
rng = random.Random(6938)
omega = cmath.exp(2j*math.pi/3)
F = [[omega**(i*j)/math.sqrt(3) for j in r] for i in r]
Z = [omega**k for k in r]


def mul(a,b):
    return [[sum(a[i][k]*b[k][j] for k in r) for j in r] for i in r]


def adj(a):
    return [[a[j][i].conjugate() for j in r] for i in r]


def diag(x):
    return [[x[i] if i==j else 0 for j in r] for i in r]


def norm(a,b):
    return math.sqrt(sum(abs(a[i][j]-b[i][j])**2 for i in r for j in r))


def random_unitary():
    rows = []
    for _ in r:
        v = [complex(rng.gauss(0,1),rng.gauss(0,1)) for j in r]
        for u in rows:
            h = sum(x*y.conjugate() for x,y in zip(v,u))
            v = [x-h*y for x,y in zip(v,u)]
        d = math.sqrt(sum(abs(x)**2 for x in v))
        rows.append([x/d for x in v])
    return rows


def unit(x):
    return x/abs(x) if x else 1


def close(coeff):
    # Unit multipliers on 3 nonzero coefficients. The tests avoid zero faces.
    a,b,c = map(abs,coeff)
    co = min(1., max(-1., (c*c-a*a-b*b)/(2*a*b)))
    h = b*cmath.exp(1j*math.acos(co))
    turns = [unit(x/y) for x,y in zip([a,h,-a-h],coeff)]
    z = cmath.exp(-1j*cmath.phase(math.prod(turns))/3)
    return [x*z for x in turns]


def lengths(u,t):
    v = mul(mul(u,diag([cmath.exp(1j*k*t) for k in r])),F)
    b = mul(adj(v),mul(diag(Z),v))
    return [b[k][(k+1)%3] for k in r]


def solve(u):
    a = list(map(abs,lengths(u,0)))
    j = a.index(max(a))
    left,right = 0.,2*math.pi/3
    four = 2*a[j]<=sum(a)
    if not four:
        for _ in range(60):
            t = (left+right)/2
            v = list(map(abs,lengths(u,t)))
            if 2*v[j]>sum(v):
                left = t
            else:
                right = t
    t = 0. if four else right
    b = lengths(u,t)
    x,y,z = close(b)
    p = [1,x,x*y]
    d = diag([cmath.exp(1j*k*t) for k in r])
    c = mul(F,mul(diag(p),adj(F)))
    m = mul(u,mul(d,c))
    a,b,c0 = map(abs,m[0])
    x,y,z = close([a*c0,b*a,c0*b])
    row = [a,b*y,c0*x.conjugate()]
    candidates = []
    for s in (row,[v.conjugate() for v in row]):
        h = [[s[(j-i)%3] for j in r] for i in r]
        rr = [unit(m[0][j]/h[0][j]) for j in r]
        ll = [unit(m[i][0]/(rr[0]*h[i][0])) for i in r]
        out = mul(diag(ll),mul(h,mul(diag(rr),mul(adj(c),adj(d)))))
        candidates.append(norm(u,out))
    return int(four),min(candidates)


a = 1/math.sqrt(2)
u0 = mul([[a,a,0],[a,-a,0],[0,0,1]],adj(F))
v = list(map(abs,lengths(u0,0)))
assert abs(v[0]-math.sqrt(3)/2)+sum(v[1:])<1e-12
tests = [solve(random_unitary()) for _ in range(400)]
count = sum(t[0] for t in tests)
err = max(t[1] for t in tests)
assert 0<count<len(tests) and err<1e-5
print("PASS analytic-hole check, 400 reconstructions, four sufficient:", count)
print("maximum Frobenius reconstruction error",err)
