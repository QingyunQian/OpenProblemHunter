"""Check the network formula using grounded Laplacians and exact fractions."""
from kernel import degrees, form, solve, cores, eye, F, qval, lower
from independent import hit

if not __debug__:
    raise SystemExit("Enable assertions")


def network(E):
    degree = degrees(E)
    n, k = len(degree), len(E)
    assert set(degree) == set(range(n)) and min(degree.values()) >= 3
    a = [F(degree[i]-2, 2*degree[i]) for i in range(n)]
    # Ground vertex zero. Each loop contributes twice at the same endpoint.
    M = [[F(0)]*(n+k) for _ in range(n+k)]
    for e, ends in enumerate(E, n):
        for i in ends:
            c = 1/a[i]
            M[i][i] += c
            M[e][e] += c
            M[i][e] -= c
            M[e][i] -= c
    inv = solve([row[1:] for row in M[1:]], eye(n+k-1))
    V = [[F(0)]*(n+k)]+[[F(0)]+row for row in inv]

    def R(i,j):
        return V[i][i]+V[j][j]-2*V[i][j]

    C = []
    for i,j in E:
        s = a[i]+a[j]
        C.append((s-R(i,j))/(s*s))
        assert 0 <= C[-1] <= 3
    Q = [[2 + 2*R(n+i,n+j) + (C[i]+C[j])/2
          for j in range(k)] for i in range(k)]
    return Q, R, C


def chain(r, m):
    # Vertices 0,...,r-1. The terminal cycles get the spare length.
    E = [(i,i) for i in range(r)]+[(i,i+1) for i in range(r-1)]
    spare = m - 4*r + 7
    x = [spare//2]+[3]*(r-2)+[spare-spare//2]+[1]*(r-1)
    assert min(x[:r]) >= 3 and sum(x) == m
    Q, R, C = network(E)
    assert R(r, 2*r-1) == F(r-1,2)
    assert all(v == 0 for v in C[r:])
    assert Q == form(E)
    score = qval(Q,x)/(2*m)-F(1,2)
    assert score >= m-F(1,2)+F((r-1)*x[0]*x[r-1],m)
    print("rank", r, "m", m, "terminal R", R(r,2*r-1), "K/(mr)", score/(m*r))


for r in (2,3,4):
    count = entries = hits = 0
    for i,E in enumerate(cores(r)):
        Q, R, C = network(E)
        assert Q == form(E)
        count += 1
        entries += len(E)**2
        if i % 25 == 0:
            x = lower(E)
            assert qval(Q,x) == 2*sum(x)*(hit(E,x)+F(1,2))
            hits += 1
    print("rank", r, "cores", count, "matrix entries", entries, "first-hit tests", hits)
for r in (4,5,8,12,20):
    chain(r, r**3)
