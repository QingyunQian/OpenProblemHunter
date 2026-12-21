"""Small checks of the hypotheses and the distance-two boundary. Python 3."""
from itertools import product, combinations

def rank(rows, p):
    base = {}
    for row in rows:
        a = [x % p for x in row]
        for j in range(len(a)):
            if a[j] == 0:
                continue
            if j not in base:
                base[j] = [x * pow(a[j], -1, p) % p for x in a]
                break
            a = [(x-a[j]*y) % p for x, y in zip(a, base[j])]
    return len(base)

def test(p, H, r, expect):
    n, k = len(H[0]), len(H)
    assert rank(H, p) == k
    W = H[:r]
    Y = [[x*y % p for x,y in zip(u,v)] for u in H for v in H]
    T = [[sum(x*y for x,y in zip(u,v)) % p for v in Y] for u in H]
    assert rank(T[:r], p) == 0 and rank(T, p) == k-r
    def projection(C, S):
        return rank([[u[i] for i in S] for u in C], p)
    def distance(C):
        return n - max(s for s in range(n+1) if any(
            projection(C, J) < rank(C,p) for J in combinations(range(n),s)))
    dz = next(s for s in range(1,n+1) if any(
        projection(W,J) < projection(H,J) for J in combinations(range(n),s)))
    out = (dz, distance(W), distance(H), distance(Y))
    assert out == expect and 2*(k-r)+3*(dz-1) == n+1 and rank(Y,p) == 2*k-1
    print("p n k r", p,n,k,r,"dZ dR dH dY",*out)
    for mask in range(1 << n):
        B = [i for i in range(n) if mask >> i & 1]
        S = [i for i in range(n) if i not in B]
        if projection(W,B) < r:
            assert projection(H,B) == projection(W,B)
            assert projection(H,S) == k
    print("restriction and complement checks", 1 << n)

test(7, [[pow(x,i,7) for x in range(7)] for i in range(3)], 2, (3,6,5,3))
test(2, [[1]*8] + list(zip(*product(range(2), repeat=3))), 1, (2,8,4,2))
