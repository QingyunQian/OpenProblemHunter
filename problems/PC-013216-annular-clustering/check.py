"""Optional exact small-geometry checks for PC-13216. Python 3.9+, no packages."""
from itertools import product
from collections import Counter, defaultdict


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def edges(vertices):
    return [(v, w) for v in sorted(vertices) for w in
            [(v[0]+1, v[1]), (v[0], v[1]+1)] if w in vertices]


def order(poly, i, j):
    out = Counter()
    for (n, m), val in poly.items():
        out[n+i, m+j] += val
    return out


def scale_bridge(poly, sign1, sign2):
    result = Counter(poly)
    for i, j, factor in ((1, 0, sign1), (0, 1, sign2), (1, 1, sign1*sign2)):
        result.update({t: factor*v for t, v in order(poly, i, j).items()})
    return result


def square(Q):
    partition = Counter()
    moment = Counter()
    for spins in product((-1, 1), repeat=len(Q)):
        s = dict(zip(sorted(Q), spins))
        d = sum(s[x] != s[y] for x, y in edges(Q))
        partition[d] += 1
        moment[d] += spins[0]*spins[-1]
    return partition, moment


def together(P, R):
    ret = Counter()
    for i, n in P.items():
        for j, m in R.items():
            ret[i+j, 0] += n*m
    return ret


def geometry(L):
    minus = set(product(range(1-L, 1), repeat=2))
    plus = set(product(range(1, L+1), repeat=2))
    a, b, c = (0, 0), (1, 0), (1, 1)
    active = minus | plus | {b}
    bonds = edges(minus)+edges(plus)
    graph = bonds + [(a, b), (b, c)]
    # Check all graph distances against the ambient square metric.
    adj = defaultdict(list)
    for x, y in graph:
        adj[x].append(y)
        adj[y].append(x)
    for x in active:
        dist = {x: 0}
        queue = [x]
        for z in queue:
            for y in adj[z]:
                if y not in dist:
                    dist[y] = 1 + dist[z]
                    queue.append(y)
        for y in active:
            require(dist[y] == abs(x[0]-y[0])+abs(x[1]-y[1]), 'metric')
    if L > 3:
        print('L', L, 'all ordered active vertex pairs:', len(active)**2)
        return
    # Record coefficients in q=exp(-2J), r=exp(-2J_bc) without specializing.
    sites = sorted(active)
    u, v = min(minus), max(plus)
    ix = {x: j for j, x in enumerate(sites)}
    E = [(ix[x], ix[y]) for x, y in bonds]
    Z, M1, M2, M12 = [Counter() for _ in range(4)]
    for s in product((-1, 1), repeat=len(active)):
        x = s[ix[a]]*s[ix[b]]
        y = s[ix[u]]*s[ix[v]]
        d = sum(s[i] != s[j] for i, j in E) + (x < 0)
        t = (d, int(s[ix[b]] != s[ix[c]]))
        Z[t] += 1
        M1[t] += x
        M2[t] += y
        M12[t] += x*y
    z, m = square(minus)
    p, h = together(z, z), together(m, m)
    for lhs, rhs in ((Z, scale_bridge(p, 1, 1)), (M1, scale_bridge(p, -1, 1)),
                     (M2, scale_bridge(h, -1, -1)), (M12, scale_bridge(h, 1, -1))):
        # Independent spin lifts of isolated squares give a factor of two.
        require(all(2*lhs[k] == rhs[k] for k in set(lhs) | set(rhs)), 'coefficients')
    print('L', L, 'active spin configurations:', 2**len(active), 'four polynomials agree')


def quantum():
    # A fixed ordered word of four noncommuting events. Free spins participate.
    # For 4x4, compare diagonal weights and X,Y,Z matrix elements before and
    # after reducing to initial defects. Record the defect count at each slice.
    sites = sorted(product(range(-1, 3), repeat=2))
    Q = set(product((-1, 0), repeat=2))
    R = set(product((1, 2), repeat=2))
    a, b, c, f = (0, 0), (1, 0), (1, 1), (0, 1)
    strong = edges(Q)+edges(R)+[(a, b), (b, c)]
    active = sorted(Q | R | {b})
    # f is a spectator at the central coupling. Reverse one product to test signs.
    words = [(((a,'Y'), (f,'Z')), ((a,'X'),), ((f,'Z'), (c,'Y')), ((c,'X'),)),
             (((a,'X'),), ((a,'Y'), (f,'Z')), ((f,'Z'), (c,'Y')), ((c,'X'),))]
    def record(s, word, use_bonds):
        start = s.copy()
        phases = -1  # exactly two factors of i from the two Y operators
        slices = []
        t = [s[x]*s[y] for x, y in strong]
        eta = dict.fromkeys(sites, 1)
        for ev in ((),)+word:
            for v, op in ev:
                if use_bonds:
                    if op in 'YZ':
                        phases *= eta[v]
                    if op in 'XY':
                        eta[v] *= -1
                else:
                    if op in 'YZ':
                        phases *= s[v]
                    if op in 'XY':
                        s[v] *= -1
            if use_bonds:
                u = [w*eta[x]*eta[y] for w, (x,y) in zip(t, strong)]
            else:
                u = [s[x]*s[y] for x,y in strong]
            slices.extend((u[:-1].count(-1), int(u[-1] == -1)))
        if use_bonds:
            # Two spectator charges cancel and a,c are joined by the neck.
            phases *= t[-2]*t[-1]
            require(all(v == 1 for v in eta.values()), 'flip parity')
        else:
            require(start == s, 'trace closure')
        require(phases in (1, -1), 'phase')
        return tuple(slices), phases
    polys = []
    for word in words:
        direct, reduced = Counter(), Counter()
        for ss in product((-1,1), repeat=len(sites)):
            t, g = record(dict(zip(sites, ss)), word, False)
            direct[t] += g
        for ss in product((-1,1), repeat=len(active)-1):
            s = dict.fromkeys(sites, 1)
            s.update(dict(zip(active[1:], ss)))
            t, g = record(s, word, True)
            reduced[t] += (2**(len(sites)-len(active)+1))*g
        require(direct == reduced, 'Duhamel word')
        polys.append(direct)
    require(any(polys[0].values()) and all(polys[0][t] == -polys[1][t]
                                           for t in set(polys[0]) | set(polys[1])), 'order sign')
    print('two ordered event words: exact slice coefficients agree, opposite signs')


if __name__ == '__main__':
    for size in [2, 3, 4, 13]:
        geometry(size)
    quantum()
    print('passed')
