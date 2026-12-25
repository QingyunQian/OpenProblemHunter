def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations
from collections import Counter

for n in range(3, 6):
    edges = list(combinations(range(n), 2))
    whole = (1 << n) - 1
    u = [k*(n-k)+k for k in range(n+1)]
    u[n] = 0
    count = star = 0
    for mask in range(1, 1 << len(edges)):
        E = [e for h,e in enumerate(edges) if mask >> h & 1]
        V = {0}
        for _ in range(n):
            for a,b in E:
                if {a,b} & V:
                    V.update((a,b))
        if len(V) < n:
            continue
        count += 1
        deg = [sum(i in e for e in E) for i in range(n)]
        g = lambda i,j: int(tuple(sorted((i,j))) in E)
        if len(set(deg)) > 1 and all(
            g(i,k)-g(i,l)==g(j,k)-g(j,l)
            for i,j in edges for k,l in edges if len({i,j,k,l})==4):
            check(sorted(deg)==[1]*(n-1)+[n-1])
            star += 1
        rows = Counter()
        bits = [(1<<a)|(1<<b) for a,b in E]
        for s in range(1,whole):
            for m in bits:
                x = u[s.bit_count()]
                if (s&m) in (0,m):
                    rows[s] += 5*x
                else:
                    rows[s|m] += 2*x
                    rows[s&~m] += 2*x
        for s in range(1,whole):
            k = s.bit_count()
            a = sum((s&m)==m for m in bits)
            b = sum((s&m)==0 for m in bits)
            check(rows[s] == a*(5*u[k]+4*u[k-1])+b*(5*u[k]+4*u[k+1]))
    check(star==n)
    print(n, 'connected', count, 'irregular exceptions', star)
