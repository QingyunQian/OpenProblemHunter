"""Independent finite checks for the strict-field results. Python 3.8+."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial


def require(ok, where):
    if not ok:
        raise ArithmeticError(where)


def canon(path):
    relabel = {}
    out = []
    for k in path:
        if abs(k) not in relabel:
            relabel[abs(k)] = (len(relabel)+1)*(1 if k > 0 else -1)
        out.append(relabel[abs(k)]*(1 if k > 0 else -1))
    return tuple(out)


def extensions(path, d):
    # The new endpoint cannot coincide with any old vertex.
    delta = [0]*d
    bad = set()
    for step in reversed(path):
        delta[abs(step)-1] += 1 if step > 0 else -1
        if sum(map(abs, delta)) == 1:
            bad.update(-(j+1)*x for j,x in enumerate(delta) if x)
    return [s*j for j in range(1,d+1) for s in (-1,1) if s*j not in bad]


def transitions(d, memory):
    states = {()}
    for _ in range(memory):
        states = {canon(p+(s,)) for p in states for s in extensions(p,d)}
    states = sorted(states)
    lookup = {p:i for i,p in enumerate(states)}
    rows = [Counter(lookup[canon(p[1:]+(s,))] for s in extensions(p,d))
            for p in states]
    require(all(sum(row.values()) <= 2*d-1 for row in rows), 'degree')
    return rows


def ratio(x):
    # Rational upper bound on I1(x)/I0(x) for 0 < x < 1.
    require(0 < x < 1, 'Bessel argument')
    terms = [(x*x/4)**j / factorial(j)**2 for j in range(17)]
    numerator = sum(y*x/(2*(j+1)) for j,y in enumerate(terms))
    tail = terms[-1]*x/(2*17)*Q(1,4*17*18-1)
    return (numerator+tail)/sum(terms)


def path_test(d, beta):
    rows = transitions(d,7)
    weight = [1]*len(rows)
    for _ in range(32):
        prev = weight
        weight = [sum(mult*prev[j] for j,mult in row.items()) for row in rows]
    r = max(Q(a,b) for a,b in zip(weight,prev))
    print('dimension',d,'states',len(rows),'max ratio',r)
    print('minimum weight',min(prev),'maximum weight',max(prev))
    print('beta',beta,'margin times 1e9 (floor)',(1-r*ratio(beta))*10**9//1)
    require(r*ratio(beta)<1,'contraction')

def fourier_test():
    # Bits represent half-turns, characters are Walsh signs.
    n = 8
    labels = range(1 << n)
    def flip(k,x):
        return (-1)**(bin(k & x).count('1'))
    terms = {0:4,1:2,3:5,4:3,13:-8,19:9,67:-5,131:7,193:13,255:11}
    values = [sum(c*flip(k,x) for k,c in terms.items()) for x in labels]
    def projection(inside, exterior):
        free = [x for x in labels if not (x & (inside|exterior))]
        observed = [x for x in labels if x & (inside|exterior) == x]
        out = {}
        for x in observed:
            lhs = Q(sum(values[x|u]-values[(x^inside)|u] for u in free),
                    2*len(free))
            rhs = sum(c*flip(k,x) for k,c in terms.items()
                      if (k & (inside|exterior)) == k and flip(k,inside) == -1)
            require(lhs == rhs,'conditional Fourier mask')
            out[x] = lhs
        return out
    full = projection(255,0)
    parent = projection(15,192)
    children = (projection(3,192),projection(12,192))
    for exterior in (0,64,128,192):
        energy = components = residual = 0
        for i in range(16):
            x = i|exterior
            total = children[0][x&195]+children[1][x&204]
            energy += parent[x]**2
            components += total**2
            residual += (total-parent[x])**2
        require(energy == components + residual and residual > 0,'fixed exterior')
    local = [[Q(full[x]-full[x^(1 << j)],2) for j in range(n)] for x in labels]
    # Given x, the probability of a single bit changing at refresh rate 1/3 is 1/6.
    dist = [bin(mask).count('1') for mask in labels]
    require(all(v.denominator == 1 for row in local for v in row),'integrality')
    dot = [[int(v) for v in row] for row in local]
    raw = sum(5**(n-dist[x^y])*sum(a*b for a,b in zip(dot[x],dot[y]))
              for x in labels for y in labels)
    actual = Q(raw,6**n*len(labels))
    predicted = sum(c*c*dist[k]*Q(2,3)**dist[k] for k,c in terms.items() if dist[k]%2)
    require(actual == predicted, 'refresh multiplier')
    print('exterior masks, conditional variance and refresh identity:',actual)


if __name__ == '__main__':
    path_test(3,Q(428104,10**6))
    path_test(4,Q(296008,10**6))
    fourier_test()
    print('PASS')
