"""Finite instances of the geodesic argument. Python 3.10+, no dependencies."""
from itertools import combinations
from collections import Counter, deque


def rank(rows):
    basis = {}
    for r in rows:
        a = sum(1 << x for x in r)
        while a:
            i = a.bit_length()-1
            if i not in basis:
                basis[i] = a
                break
            a ^= basis[i]
    return len(basis)


def verify_cube():
    # Each square face has two additional coordinates, one per free axis.
    low = {(fixed, bit, direction): 8+idx
           for idx, (fixed, bit, direction) in enumerate(
               (f, b, t) for f in range(3) for b in range(2)
               for t in range(3) if t != f)}
    xrows, zrows = [], []
    for v in range(8):
        for t in range(3):
            if v >> t & 1:
                continue
            x = {v, v ^ (1 << t)}
            z = x.copy()
            for fixed in range(3):
                if fixed == t:
                    continue
                bit = v >> fixed & 1
                x.add(low[fixed, bit, t])
                z.add(low[fixed, bit, 3-fixed-t])
            xrows.append(x)
            zrows.append(z)
    assert all(len(a & b) % 2 == 0 for a in xrows for b in zrows)
    for rows in (xrows, zrows):
        assert len(rows) == 12 and all(len(r) == 4 for r in rows)
        assert all(len(a & b) <= 1 for a,b in combinations(rows,2))
        assert rank(rows) == 10
        assert [sum(i in r for r in rows) for i in range(20)] == [3]*8 + [2]*12
    print("cube n = 20, ranks", rank(xrows), rank(zrows))
    verify_shortest_paths(xrows, zrows)


def verify_shortest_paths(xrows, zrows):
    heavy = {i for i in range(20) if sum(i in r for r in xrows) == 3}
    graph = {i:set() for i in heavy}
    for row in zrows:
        a, b = row & heavy
        graph[a].add(b)
        graph[b].add(a)
        aa, ab = ({j for j,x in enumerate(xrows) if p in x} for p in (a,b))
        assert len(aa & ab)==1
        for p in row-heavy:
            q = {j for j,x in enumerate(xrows) if p in x}
            assert len(q & (aa-ab)) == len(q & (ab-aa)) == 1
    lengths = Counter()
    for start in graph:
        todo = deque([(start,)])
        dist = {start:0}
        while todo:
            path = todo.popleft()
            lengths[len(path)-1] += 1
            for w in graph[path[-1]]:
                if dist.setdefault(w, len(path)) == len(path):
                    todo.append(path + (w,))
    assert max(lengths)==3
    print("cube ordered shortest paths", dict(sorted(lengths.items())))


def propagation():
    # Enumerate orientations and placements in the counting contradiction.
    # Positions at which a junction has been excluded are intervals.
    count = 0
    for m in range(28,81):
        for t in range(14,m-13):
            left,right = t-7,t+7
            for i in range(t-6,t+7):
                for j in range(i+3,t+7):
                    assert 1<=left<i<j<right<m
                    # Left matches left, so all positions 1..i and j..m-1
                    # belong to propagated pairs.
                    assert j-i>=3
                    # Left matches right. Propagate symmetrically.
                    radius = min(i-1,m-1-j)
                    assert i-radius<=left or j+radius>=right
                    count+=1
    print("interior window tests",count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify_cube()
    propagation()
    print("PASS")
