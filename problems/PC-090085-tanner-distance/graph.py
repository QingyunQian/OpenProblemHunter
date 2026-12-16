"""Graph export. Binary elimination, quotient tests and simultaneous permutations
adapted from Qingyun Qian's PC-90083/84 instance.py (Apache-2.0), commit
48e1f7f1ee46eab564d5111456bece7ab8d4f82a in QingyunQian/OpenProblemHunter.
Modified for parameterized 504-qubit input, source hashes and validation."""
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



# DistQLDPC fae495bce77d6fff2cbb308aaca0676b45c8e98e, TN_504_2_25to34.
# Numeric decomposition of the binary check matrices, packed low bit first.
EXPECTED = dict(x='b57ef6c3db80c3bed0fca078a6a99a09aaf3cf612763418fd0a885fdd09a4780',
                z='31223a0e5f3b800f996d6ebdcdda79b31dbd9d412a5c50043989fc8be8d8fb15')
GRAPH = '94b3c1a29b3adde629bea0ae6e117551a052bc5109efd308e1b68f63a4519cee'
A = [0,1,7,4,5,3]
B = [0,4,5,8,12,13]
LABELS = {
    'x': [([3,5,6,1,2,4], [1,2,4,3,5,6]), ([3,4,5,2,6,1], [1,2,5,4,3,6])],
    'z': [([1,2,4,3,5,6], [3,5,2,6,1,4]), ([1,6,2,5,4,3], [3,5,6,1,2,4])],
}
# Zero-based DistQLDPC GH-146 X witness.
WITNESS = [47,70,75,81,120,157,159,161,163,241,245,247,249,266,267,268,285,
           287,288,294,296,315,316,350,411,412,415,419,482,493,495,496,501,503]

def add(a, b):
    return 2*((a//2 + b//2) % 7) + ((a ^ b) & 1)

def matrix(h):
    rows = [0]*252
    for i in range(6):
        for j in range(6):
            for g in range(14):
                e = 84*i + 14*j + g
                if h == 'x':
                    ends = (g, add(add(g, A[i]), B[j]))
                else:
                    ends = (add(g, B[j]), add(g, A[i]))
                for s, (u, v) in enumerate(LABELS[h]):
                    label = sum(v[j] << (3*k) for k in range(3) if u[i]>>k & 1)
                    for k in range(9):
                        if label>>k & 1:
                            rows[s*126 + 14*k + ends[s]] |= 1 << e
    raw = ''.join(' '.join(f'{r:0504b}'[::-1])+'\n' for r in rows).encode('ascii')
    assert sha256(raw).hexdigest() == EXPECTED[h]
    print(f'H{h} 252x504 rank={len(basis(rows))} SHA256={EXPECTED[h]}')
    return rows

def main(dest):
    if not __debug__:
        raise RuntimeError('Enable assertions')
    hx, hz = map(matrix, 'xz')
    assert len(basis(hx)) == len(basis(hz)) == 251
    assert all((x & z).bit_count() % 2 == 0 for x in hx for z in hz)
    assert len(set(WITNESS)) == len(WITNESS) == 34
    w = sum(1 << i for i in WITNESS)
    assert w.bit_count() == 34 and w.bit_length() <= 504
    assert not any((r&w).bit_count() % 2 for r in hz)
    assert len(basis(hx+[w])) == 252
    graphs = [graph(14,h,tests(504,h,s)) for h,s in [(hz,hx),(hx,hz)]]
    group = symmetries(14,graphs)
    assert len(set(group)) == 14
    print('CSS passed, both augmented ranks 253, X witness weight 34, rank(Hx+w) 252')
    for edges in graphs:
        for p in group:
            for n, (a,b,x,y,_) in enumerate(edges):
                assert edges[n-n%14+p[n%14]][:4] == (p[a],p[b],x,y)
        for s in (0,1):
            for i in range(14):
                labels = [e[2+s] for e in edges if e[s] == i]
                assert len(labels) == len(set(labels)) == 36 and min(labels) > 0
    with dest.open('w',encoding='ascii',newline='\n') as out:
        print(14,2,file=out)
        for p in group:
            print(*p,file=out)
        for edges in graphs:
            for e in edges:
                print(*e,file=out)
    assert sha256(dest.read_bytes()).hexdigest() == GRAPH
    print('Export matches original run graph SHA256='+GRAPH)

if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('graph504.txt'))
    if len(sys.argv)>2:
        Path(sys.argv[2]).write_text(" ".join(map(str,WITNESS))+"\n",encoding="ascii")
