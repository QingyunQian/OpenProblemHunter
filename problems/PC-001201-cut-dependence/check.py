"""Exact checks of the witnesses in PC-1201, standard library only."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import defaultdict
from math import comb


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def experiment(m, n):
    # m>=3 and n>=4. The normalization S accounts for overlapping rectangles.
    S = comb(m-1, 2)*comb(n-1, 3)
    N = m*n
    words = list(product(range(m), range(n)))
    gram = defaultdict(int)
    outcomes = violations = extensions = 0
    total = [0]*4
    hist = [defaultdict(int) for _ in range(4)]
    for A in combinations(range(m), 3):
        for B in combinations(range(n), 4):
            cells = list(product(A, B))
            for r, c in cells:
                outcomes += 1
                # Row of 6U on one embedded rectangle.
                w = {(i,j): 6*int(r == i and c == j)
                     - (3*int(i == r)-1)*(4*int(j == c)-1) for i,j in cells}
                for p in cells:
                    for q in cells:
                        gram[p,q] += w[p]*w[q]
                rows = [sum(w.get((i,j), 0) for j in range(n)) for i in range(m)]
                cols = [sum(w.get((i,j), 0) for i in range(m)) for j in range(n)]
                # Probabilities in units 1/(36 S m n). Cells are summed before
                # squaring on the coherent axes, after squaring on recorded axes.
                a = sum(rows)**2
                b = [x*x for x in rows]
                d = [x*x for x in cols]
                e = {p: w.get(p, 0)**2 for p in words}
                sums = [a, sum(b), sum(d), sum(e.values())]
                require(sums == [36]*4, 'W marginal')
                for z in range(4):
                    total[z] += sums[z]
                violations += (sum(b)-b[r])+(sum(d)-d[c])+e[r,c]
                extensions += sum(bool(a and b[i] and d[j] and e[i,j]) for i,j in words)
                # TV distance for i = r conditional on this W outcome.
                hist[0][F(b[r], a)] += 1
                hist[1][F(sum(e[r,j] for j in range(n)), a)] += 1
                hist[2][F(d[c], a)] += 1
                hist[3][F(sum(e[i,c] for i in range(m)), a)] += 1
    require(all(gram[p,q] == 36*S*int(p == q) for p in words for q in words), 'POVM')
    require(total == [36*S*N]*4, 'normalization')
    require(not violations and not extensions, 'global support')
    require([dict(x) for x in hist] == [{v: outcomes} for v in
            [F(1), F(1,3), F(1), F(1,2)]], 'conditional response')
    print(m, n, 'outcomes', outcomes, 'assignment extensions', extensions,
          'loss', F(violations,36*S*N), 'W marginal uniform in all cuts')


def binary(n):
    # Sum effects for both array types exactly. On each embedded 2 by 9,
    # use 6*A and 6*sqrt(3)*B. Multiply integer outer products by 3 or 1.
    cells = list(product(range(2), range(n)))
    gram = defaultdict(int)
    totals = [0]*4
    extensions = zero_grand = count = 0
    for cols in combinations(range(n), 9):
        for S in combinations(cols, 3):
            for first in range(2):
                for kind, factor in [('A', 3), ('B', 1)]:
                    w = {}
                    for i,j in product(range(2), cols):
                        if kind == 'A' and i == first:
                            w[i,j] = 0 if j in S else 1
                        else:
                            w[i,j] = 2 if j in S else -1
                    for p in w:
                        for q in w:
                            gram[p,q] += factor*w[p]*w[q]
                    row = [sum(w[i,j] for j in cols) for i in range(2)]
                    col = {j: w[0,j]+w[1,j] for j in cols}
                    h = sum(row)
                    scores = [sum(z*z for z in seq) for seq in
                              (w.values(), row, col.values(), [h])]
                    for k,g in enumerate(scores):
                        totals[k] += factor*g
                    extensions += sum(bool(h and row[i] and col[j] and w[i,j])
                                      for i,j in w)
                    count += 1
                    zero_grand += int(h == 0)
    scale = 108*2*comb(9,3)*comb(n-1,8)
    require(all(18*gram[p,q] == scale*int(p == q) for p in cells for q in cells),
            'binary POVM')
    require(totals == [scale*2*n//18]*4, 'binary normalization')
    require(extensions == 0 and 2*zero_grand == count, 'binary support')
    print(2, n, 'outcomes', count, 'assignment extensions', extensions,
          'zero coherent mass outcomes', zero_grand)


def sparse():
    # A = X12/8, D = X34/8. For real unnormalized columns, evaluate both
    # branches and the classical-cut mixture exactly on a finite grid.
    counts = [0]*5
    for v in product(range(-2,3), repeat=4):
        s = sum(a*a for a in v)
        if not s:
            continue
        a = F(v[0]*v[1], 4*s)
        d = F(v[2]*v[3], 4*s)
        def probs(q):
            return (q/2+a, q/2-a, 1-q)
        plus, minus = probs(F(1,2)), probs(F(1,2)+2*d)
        mix = tuple((p+q)/2 for p,q in zip(plus, minus))
        require(min(plus+minus) >= 0 and sum(plus) == sum(minus) == 1, 'positive')
        det = plus[0]*(1-mix[2])-mix[0]*(1-plus[2])
        require(det == a*d, 'sparse determinant')
        counts[sum(x != 0 for x in v)] += int(det != 0)
    require(counts == [0,0,0,0,256], 'sparse support')
    print('nonzero conditional determinants by support size 1 through 4:', counts[1:])


if __name__ == '__main__':
    sparse()
    for m,n in ((3,4),(3,5),(4,4),(4,5),(5,6)):
        experiment(m,n)
    for n in (9, 10):
        binary(n)
    print('all exact checks passed')
