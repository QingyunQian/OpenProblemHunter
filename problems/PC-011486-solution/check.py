# SPDX-License-Identifier: Apache-2.0
"""Check record variance from the augmented chain and the sharp examples."""
from fractions import Fraction as Q
from math import log, atanh, sqrt, isclose
from itertools import product


def linear(a, b):
    m = [[Q(x) for x in row] + [Q(y)] for row, y in zip(a, b)]
    for i in range(len(m)):
        k = next(k for k in range(i, len(m)) if m[k][i])
        m[i], m[k] = m[k], m[i]
        m[i] = [v / m[i][i] for v in m[i]]
        for k, row in enumerate(m):
            if k != i and row[i]:
                m[k] = [v - row[i]*w for v, w in zip(row, m[i])]
    return [row[-1] for row in m]


def augmented(rates, marks):
    start = next(iter(marks))
    states = [(start, marks[start])]
    edges = []
    for i, (x, a) in enumerate(states):
        for y, rate in rates[x]:
            b = marks.get(y, a)
            if (y, b) not in states:
                states.append((y, b))
            d = int((a, b) == (0, 1)) - int((a, b) == (1, 0))
            edges.append((i, states.index((y, b)), Q(rate), d))
    n = len(states)
    g = [[Q(0)]*n for _ in range(n)]
    mean = [Q(0)]*n
    killed = [[Q(0)]*n for _ in range(n)]
    for i, k, u, d in edges:
        g[i][i] -= u
        g[i][k] += u
        killed[i][i] -= u
        if states[i][1] == states[k][1]:
            killed[i][k] += u
        mean[i] += u*d
    pi = linear(list(zip(*g))[:-1] + [[1]*n], [0]*(n-1) + [1])
    assert min(pi) > 0
    j = sum(x*y for x, y in zip(pi, mean))
    h = linear(g[:-1] + [pi], [j-u for u in mean[:-1]] + [0])
    v = sum(pi[i]*u*(d+h[k]-h[i])**2 for i, k, u, d in edges)
    residual = linear(killed, [-1]*n)
    w = 2*sum(x*y for x, y in zip(pi, residual))
    return j, v, w


for j, v in [(Q(3, 2), Q(5, 3)), (Q(2), Q(1))]:
    last = float("inf")
    for k in [1, 2, 8, 32]:
        n, c = 21*k, Q(2, 21*k)
        up, down = (v/c**2 + j/c)/2, (v/c**2 - j/c)/2
        s = (up-down)*log(up/down)
        assert 2*j*j/v < s < last
        last = s
        r = down/up
        gaps = [k*i for i in range(1, 7)]
        p = [(1-r**gaps[i-1])/(1-r**(gaps[i-1]+gaps[i])) for i in range(6)]
        loop = [p[i]*(1-p[(i+1)%6]) for i in range(6)]
        assert p[0] != p[3] and loop[:3] != loop[3:]
        if k <= 2:
            rates = {i: [((i+1)%n, up), ((i-1)%n, down)] for i in range(n)}
            marks = {sum(gaps[:i]): i%3 for i in range(6)}
            a, b, w = augmented(rates, marks)
            assert (a, b) == (j, v)
            assert 2*j*j/(sqrt(v)+j*sqrt(w))**2 < s
    print("exact j, v:", j, v, "last sigma / bound: %.7f" % (last*v/(2*j*j)))

# A hidden hub touches all three labels, violating the triangle criterion.
# Directed triangle plus bidirectional star, uniform microscopic invariant law.
for u, r, x in product([2, 4, 9], [1, 2], [1, 3]):
    graph = {i: [((i+1)%3, u), ((i-1)%3, r), (3, x)] for i in range(3)}
    graph[3] = [(i, x) for i in range(3)]
    j, v, w = augmented(graph, {i: i for i in range(3)})
    assert j == Q(u-r, 4)
    assert 2*j*j/(sqrt(v)+abs(j)*sqrt(w))**2 <= .75*(u-r)*log(u/r)
print("12 non-liftable hub networks checked")

# Reversal pairs, with worst allowed bounded endpoint perturbations.
for t, q, e, f in product([2, 5, 9], [2, 3, 5], [-1, 0, 1], [-1, 0, 1]):
    p = q/(1+q)
    m = abs(p*(t+e)+(1-p)*(-t+f))
    s = sqrt(p*(1-p))*abs(2*t+e-f)
    z = 0 if m <= 1 else (m*sqrt(m*m+s*s-1)-s)/(m*m+s*s)
    assert 2*z*atanh(z) <= (2*p-1)*log(q)+1e-12
    assert isclose(2*(2*p-1)*atanh(2*p-1), (2*p-1)*log(q))
print("81 finite-window comparisons checked")

# A pendant site at x=12 resets the last label. Test both separated and connected labels.
def counterexample(link):
    graph = {i:[((i+1)%39,7),((i-1)%39,5)] for i in range(39)}
    graph[12].append((39,1))
    graph[39]=[(12,1)]
    marks={0:0,39:2}
    marks.update({x:[1,0,2][(x-24)%3] for x in range(24,39)})
    if link:
        for label in range(3):
            a=sorted(i for i in marks if marks[i]==label)
            for x,y in zip(a,a[1:]):
                graph[x].append((y,link))
                graph[y].append((x,link))
    j,v,w=augmented(graph,marks)
    # log(7/5) = 2 atanh(1/6). Enclose by rationals.
    t=Q(1,6)
    m=16
    lo=2*sum(t**(2*i+1)/(2*i+1) for i in range(m))
    hi=lo+2*t**(2*m+1)/((2*m+1)*(1-t*t))
    s0=Q(39,20)*lo
    s1=Q(39,20)*hi
    # Independent committor formula for the hidden 0-to-24 segment.
    def geom(k):
        return sum(Q(5,7)**i for i in range(k))
    assert j==Q(1,20)*(geom(24)/(geom(24)+geom(12)**2/7)-5)
    assert Q(-21628,100000)<j<Q(-21627,100000)
    assert Q(13846,100000)<v<Q(13848,100000)
    assert Q(65612,100000)<s0<s1<Q(65613,100000)
    R=2*j*j/v
    assert Q(6755,10000)<R<Q(6757,10000)
    print('link',link,'j %.11f v %.11f W %.11f sigma %.11f 2j^2/v %.11f ratio %.10f'%(j,v,w,s1,R,R/s1))
    assert 2*j*j/(v+j*j*w)<s0
    return R/s1
for link in (0,Q(1,100000)):
    assert counterexample(link)>Q(10296,10000)

# Inertial shear. Integrate exp(1-s) and s*exp(1-s) on [0,1]
# using separate rational moment expansions after s=exp(-u).
from math import factorial
def moment(power):
    # int_0^1 s^power (1-s)^j / j! ds = power!/(j+power+1)!
    n=22
    total=sum(Q(factorial(power),factorial(j+power+1)) for j in range(n))
    first=Q(factorial(power),factorial(n+power+1))
    upper=total+first/(1-Q(1,n+power+2))
    return total,upper

g0,g1=moment(0)
h0,h1=moment(1)
assert g0<h1+1 and h0+1<g1
v_lo,v_hi=2+g0,2+g1
s_lo,s_hi=25+h0/2,25+h1/2
R_lo,R_hi=50/v_hi,50/v_lo
assert s_hi-s_lo<Q(1,10**20) and R_hi-R_lo<Q(1,10**20)
assert R_lo-10>Q(344,100) and R_lo-12>0
assert R_hi<s_lo
# Force variance 1/2, squared mean 25, d=2, T=D=gamma=1.
assert 4*Q(51,2)+8-3*s_hi>R_hi
assert s_lo>25 and 4*Q(51,2)+8-3*s_lo < s_hi+10
assert R_hi-4*Q(51,2)-8<0
print('inertial shear j=5, v=%.9f sigma=%.9f 2j^2/v=%.9f centered bound=%.9f'%
      (v_lo,s_lo,R_lo,R_lo-10))
print('conservative range bound > 0, centered bound > 3.44')
