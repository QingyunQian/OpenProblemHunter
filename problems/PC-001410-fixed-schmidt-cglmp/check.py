"""Supplement to PC-1410. No optimization software is used."""
from itertools import product
from math import cos, sin, pi, sqrt
from fractions import Fraction as Q


def weights(a,b,u,v,d):
    return (a-b)%d, (b-u-1)%d, (u-v)%d, (v-a)%d


def slack(a,b,u,v,d):
    return -2+Q(2*sum(weights(a,b,u,v,d)),d-1)


edges = [(0,1),(2,1),(2,3),(0,3)]
total = 0
for d in range(3,9):
    for a,b,u,v in product(range(d),repeat=4):
        k = (a<b)+(b<=u)+(u<v)+(v<a)
        assert 1 <= k <= 3
        assert slack(a,b,u,v,d) == Q(2*d*(k-1),d-1)
        if len({a,b,u,v}) <= 2:
            A,B,U,V = (1 if z == min(a,b,u,v) else -1 for z in (a,b,u,v))
            assert 4*k == 6-A*B+U*B-U*V-A*V
        total += 1
print("deterministic tuples",total)

# Compare the full four-variable slack expectation with pair matrix
# elements for exact rational bases, with both zero and nonzero entries.
def house(x):
    return [[int(i==j)-Q(2*a*b,sum(t*t for t in x))
             for j,b in enumerate(x)] for i,a in enumerate(x)]


for d in range(3,7):
    mats = [house([i+1 if i != z else 0 for i in range(d)])
            for z in (d,1,2,d-1)]
    coeff = [Q(2*j,1+sum(i*i for i in range(1,d))) for j in range(1,d)]
    mass = sum(c*c for c in coeff)
    val = delta = norm = direct = Q(0)
    for labels in product(range(d),repeat=4):
        rows = [a[i] for a,i in zip(mats,labels)]
        prob = Q(1)
        for r in rows:
            prob *= r[0]**2
        if prob == 0:
            continue
        S = slack(*labels,d)
        z = sum(c*rows[s][j]*rows[t][j]/(rows[s][0]*rows[t][0])
                for s,t in edges for j,c in enumerate(coeff,1))
        norm += prob*z*z
        delta += prob*S
        val += prob*S*z
    for k,(s,t) in enumerate(edges):
        for i,l in product(range(d),repeat=2):
            labels = [0]*4
            labels[s], labels[t] = i,l
            a,b = mats[s][i],mats[t][l]
            direct += (Q(2,d-1)*weights(*labels,d)[k]*a[0]*b[0] *
                       sum(c*a[j]*b[j] for j,c in enumerate(coeff,1)))
    assert val == direct and norm <= 4*mass
    assert val**2 <= 4*Q(4*d,d-1)*delta*mass
    print("cross term",d,str(val))

for m in (1,2,3,5,13,31):
    w = [sqrt(2/(m+1))*sin(j*pi/(m+1)) for j in range(1,m+1)]
    for k in range(3):
        corr = sum(a*b for a,b in zip(w,w[k:]))
        assert 1-corr <= k*k*(1-cos(pi/(m+1)))+1e-13
        if k==1:
            assert abs(corr-cos(pi/(m+1)))<1e-13
print("sine windows 6")

# Test
# H = x^2 - (x^2-1)^2/t - t*x^6
# with replacement x^5 = ((2+4/t)*x-(4/t)*x^3)/(6*t).
# A stationary point at x=1 occurs for t=1/3.
t = Q(1,3)
for b in range(5):
    p = {b:-1/t,b+2:1+2/t,b+4:-1/t,b+6:-t}
    while max(p)>=5:
        k = max(p)
        z = p.pop(k)
        p[k-4] = p.get(k-4,0)+z*(2+4/t)/(6*t)
        p[k-2] = p.get(k-2,0)-z*(4/t)/(6*t)
    assert sum(p.values())==1-t
print("stationary reduction 5 columns")
