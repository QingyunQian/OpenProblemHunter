"""Integer identities and tiny graph checks for balanced.md."""
from collections import Counter
from itertools import combinations, product
from math import comb


def covariance():
    cases = 0
    for r in range(3, 12):
        for k in range(1, r):
            # Coordinates of the centered, normalized vector in the basis
            # of block uniforms are (r*indicator-k)/sqrt(r*k*(r-k)).
            mat = [[0 for _ in range(r)] for _ in range(r)]
            for subset in combinations(range(r), k):
                v = [r*int(i in subset)-k for i in range(r)]
                assert sum(v) == 0
                assert sum(x*x for x in v) == r*k*(r-k)
                for i in range(r):
                    for j in range(r):
                        mat[i][j] += v[i]*v[j]
            for i in range(r):
                for j in range(r):
                    lhs = mat[i][j]*(r-1)
                    rhs = (r*int(i == j)-1)*comb(r, k)*k*(r-k)
                    assert lhs == rhs
            cases += 1
    print("Block covariance identities:", cases)


def join_cycles(b, groups):
    r = sum(map(len, groups))
    n = r*b
    red, blue = {}, {}
    for start in range(0, n, b):
        for i in range(0, b, 2):
            a, c = start+i, start+i+1
            red[a], red[c] = c, a
            d = start+(i+2) % b
            blue[c], blue[d] = d, c
    expected = [set(v for block in group for v in range(b*block, b*(block+1)))
                for group in groups]
    changed = Counter()
    count = 0
    for choices in product(range(0, b, 2), repeat=r):
        wired = dict(red)
        for group in groups:
            for i, j in zip(group, group[1:]+group[:1]):
                a = b*i+choices[i]+1
                c = b*j+choices[j]
                wired[a], wired[c] = c, a
        assert all(wired[wired[i]] == i != wired[i] for i in range(n))
        diff = [i for i in range(n) if red[i] != wired[i]]
        assert len(diff) == 2*r
        changed.update(diff)
        for group in expected:
            seen = set()
            stack = [min(group)]
            while stack:
                v = stack.pop()
                if v in seen:
                    continue
                seen.add(v)
                stack.extend([blue[v], wired[v]])
            assert seen == group
        count += 1
    assert all(changed[i]*b == 2*count for i in range(n))
    return count


if __name__ == "__main__":
    covariance()
    total = 0
    for b in (4, 6, 8):
        for groups in (([0, 1], [2, 3]), ([0, 2], [1, 3, 4])):
            total += join_cycles(b, groups)
    print("Cycle joins with two components and exact rewiring rates:", total)
