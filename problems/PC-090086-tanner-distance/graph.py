"""Graph export. Binary elimination, quotient tests and simultaneous permutations
adapted from Qingyun Qian's PC-90083/84 instance.py (Apache-2.0), commit
48e1f7f1ee46eab564d5111456bece7ab8d4f82a in QingyunQian/OpenProblemHunter.
Modified for parameterized 540-qubit input, source hashes and validation."""
from pathlib import Path
from hashlib import sha256
import sys
def reduce_row(x, pivots):
    while x and x.bit_length()-1 in pivots:
        x ^= pivots[x.bit_length()-1]
    return x


def basis(rows):
    pivots = {}
    for x in rows:
        r = reduce_row(x, pivots)
        if r:
            pivots[r.bit_length()-1] = r
    return pivots


def tests(n, check, stab):
    a, b = basis(check), basis(stab)
    out = []
    for i in range(n):
        if i not in b:
            v = 1 << i
            for j in sorted(b):
                v |= ((b[j] & v).bit_count() % 2) << j
            r = reduce_row(v, a)
            if r:
                a[r.bit_length()-1] = r
                out.append(r)
    assert len(a)+len(b) == n
    assert len(basis(check+out)) == len(basis(check)) + len(out) == n-len(b)
    assert all((h & s).bit_count() % 2 == 0 for s in stab for h in check+out)
    return out


def graph(m, rows, tags):
    edges = []
    for q in range(36*m):
        ends = []
        for side in range(2):
            bits = [(r//m, r%m) for r in range(9*m) if rows[side*9*m+r] >> q & 1]
            (u,) = {j for _, j in bits}
            ends.append((u, sum(1 << i for i, _ in bits)))
        (u, a), (v, b) = ends
        edges.append((u, v, a, b, sum(((t >> q) & 1) << i for i, t in enumerate(tags))))
    return edges


def symmetries(m, graphs):
    moves = set()
    for edges in graphs:
        for j in range(36):
            block = edges[m*j:m*(j+1)]
            assert len({e[2:4] for e in block}) == 1
            for side in range(2):
                p = tuple(e[side] for e in block)
                assert sorted(p) == list(range(m))
                moves.add(p)
    group = []
    for start in range(m):
        image = {0: start}
        todo = [0]
        while todo:
            j = todo.pop()
            for p in moves:
                if p[j] not in image:
                    image[p[j]] = p[image[j]]
                    todo.append(p[j])
                assert image[p[j]] == p[image[j]]
        assert sorted(image.values()) == list(range(m))
        group.append(tuple(image[i] for i in range(m)))
    assert all(tuple(p[i] for i in q) in group for p in group for q in group)
    return group



# Input parameters extracted from TN_540_4_25to34 at DistQLDPC commit
# fae495bce77d6fff2cbb308aaca0676b45c8e98e. Every row is re-derived.
EXPECTED = dict(x="ce449f0d9cbfe76ef8331615b95705c92dc792e8ec137adc281cb802bdb31dea",
                z="1754b0322699bcc4162cae1509418ee92cd15c6af4143a1c201a1f1becb79c76")
GRAPH = "810650b58d491647406dd1b0650a29a8d4e9277e96f1f1ef5ef4799c046d0e73"
A = [0, 14, 8, 8, 9, 4]
B = [0, 1, 5, 7, 12, 14]
LABELS = {
    "x": [([3, 5, 6, 1, 2, 4], [1, 2, 4, 3, 5, 6]), ([3, 5, 4, 6, 2, 1], [1, 2, 3, 5, 6, 4])],
    "z": [([1, 2, 4, 3, 5, 6], [3, 5, 1, 2, 4, 6]), ([1, 2, 6, 4, 5, 3], [3, 5, 6, 1, 2, 4])],
}
# Zero-based X witness from DistQLDPC GH-146.
WITNESS = [3, 54, 55, 80, 85, 119, 125, 143, 175, 222, 233, 238, 248, 256, 312, 324, 339, 408, 413, 418, 428, 433, 441, 453, 454, 455, 467, 474, 504, 514, 515, 527, 531, 534]

# Extract a cyclic indexing of the fifteen labels.
CYCLE = [0, 4, 9, 8, 13, 3, 2, 7, 12, 11, 1, 6, 5, 10, 14]

def add(a,b):
    return CYCLE[(CYCLE.index(a)+CYCLE.index(b)) % 15]

def matrix(h):
    rows = [0]*270
    for i in range(6):
        for j in range(6):
            for g in range(15):
                e = 90*i + 15*j + g
                if h == 'x':
                    ends = (g, add(add(g, A[i]), B[j]))
                else:
                    ends = (add(g, B[j]), add(g, A[i]))
                for s, (u, v) in enumerate(LABELS[h]):
                    label = sum(v[j] << (3*k) for k in range(3) if u[i]>>k & 1)
                    for k in range(9):
                        if label>>k & 1:
                            rows[s*135 + 15*k + ends[s]] |= 1 << e
    raw = ''.join(' '.join(f'{r:0540b}'[::-1])+'\n' for r in rows).encode('ascii')
    assert sha256(raw).hexdigest() == EXPECTED[h]
    print(f'H{h} 270x540 rank={len(basis(rows))} SHA256={EXPECTED[h]}')
    return rows

def main(dest):
    if not __debug__:
        raise RuntimeError('Enable assertions')
    hx, hz = map(matrix, 'xz')
    assert len(basis(hx)) == len(basis(hz)) == 268
    assert all((x & z).bit_count() % 2 == 0 for x in hx for z in hz)
    assert len(set(WITNESS)) == len(WITNESS) == 34
    w = sum(1 << i for i in WITNESS)
    assert w.bit_count() == 34 and w.bit_length() <= 540
    assert not any((r&w).bit_count() % 2 for r in hz)
    assert len(basis(hx+[w])) == 269
    graphs = [graph(15,h,tests(540,h,s)) for h,s in [(hz,hx),(hx,hz)]]
    group = symmetries(15,graphs)
    assert len(set(group)) == 15
    print('CSS passed, both augmented ranks 272, X witness weight 34, rank(Hx+w) 269')
    for edges in graphs:
        for p in group:
            for n, (a,b,x,y,_) in enumerate(edges):
                assert edges[n-n%15+p[n%15]][:4] == (p[a],p[b],x,y)
        for s in (0,1):
            for i in range(15):
                labels = [e[2+s] for e in edges if e[s] == i]
                assert len(labels) == len(set(labels)) == 36 and min(labels) > 0
    with dest.open('w',encoding='ascii',newline='\n') as out:
        print(15,4,file=out)
        for p in group:
            print(*p,file=out)
        for edges in graphs:
            for e in edges:
                print(*e,file=out)
    assert sha256(dest.read_bytes()).hexdigest() == GRAPH
    print('Export matches original run graph SHA256='+GRAPH)

if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('graph540.txt'))
    if len(sys.argv)>2:
        Path(sys.argv[2]).write_text(" ".join(map(str,WITNESS))+"\n",encoding="ascii")
