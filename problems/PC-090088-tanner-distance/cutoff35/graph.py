"""Graph export. Binary elimination, quotient tests and simultaneous permutations
adapted from Qingyun Qian's PC-90083/84 instance.py (Apache-2.0), commit
48e1f7f1ee46eab564d5111456bece7ab8d4f82a in QingyunQian/OpenProblemHunter.
Modified for parameterized 612-qubit input, source hashes and validation."""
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



# Numerical input reconstructed from the frozen DistQLDPC matrices.
EXPECTED = {
    "x":"25fa7fd848b5962155b7341ed968ed568c97c694c5aca024979a710fc6f58831",
    "z":"862edde5942a2d6e79cd33cb7a26c4371e18b539b46be39ef6517e053b3b6c6d",
}
GRAPH="fe41caca55364d0bf1b0315ba87ecd6b4fc4e8ede3a0b31dae78c431a9620f6d"
A=[0,8,7,5,2,1]
B=[0,1,3,4,7,9]
LABELS={
    "x": [([3,5,6,1,2,4],[1,2,4,3,5,6]), ([3,5,4,6,2,1],[1,2,3,5,4,6])],
    "z": [([1,2,4,3,5,6],[3,5,1,2,6,4]), ([1,2,6,4,5,3],[3,5,6,1,2,4])],
}
# Zero-based Z support from GH-146.
WITNESS=[74,112,160,167,178,185,220,231,234,246,251,254,273,279,285,288,296,299,316,320,
         337,363,381,382,389,397,398,435,450,466,472,477,482,503,518,574,575,579,588,593]

def matrix(h):
    rows=[0]*306
    for i in range(6):
        for j in range(6):
            for g in range(17):
                e=102*i+17*j+g
                ends = (g,g+A[i]+B[j]) if h=='x' else (g+B[j],g+A[i])
                for s,(u,v) in enumerate(LABELS[h]):
                    label=sum(v[j]<<(3*k) for k in range(3) if u[i]>>k&1)
                    for k in range(9):
                        if label>>k&1:
                            rows[153*s+17*k+(ends[s]%17)] |= 1<<e
    raw=''.join(' '.join(f'{r:0612b}'[::-1])+'\n' for r in rows).encode('ascii')
    assert sha256(raw).hexdigest()==EXPECTED[h]
    print(f'H{h} 306x612 rank={len(basis(rows))} SHA256={EXPECTED[h]}')
    return rows

def main(dest,wit):
    if not __debug__:
        raise RuntimeError('Enable assertions')
    hx,hz=map(matrix,'xz')
    assert len(basis(hx))==len(basis(hz))==305
    assert all((x&z).bit_count()%2==0 for x in hx for z in hz)
    assert len(set(WITNESS))==len(WITNESS)==40
    w=sum(1<<i for i in WITNESS)
    assert w.bit_length()<=612 and not any((w&x).bit_count()%2 for x in hx)
    assert len(basis(hz+[w]))==306
    graphs=[graph(17,h,tests(612,h,s)) for h,s in [(hz,hx),(hx,hz)]]
    group=symmetries(17,graphs)
    assert group==[tuple((j+i)%17 for j in range(17)) for i in range(17)]
    print('CSS passed, augmented ranks 307, Z witness weight 40, rank(Hz+w) 306')
    with dest.open('w',encoding='ascii',newline='\n') as out:
        print(17,2,file=out)
        for p in group:print(*p,file=out)
        for edges in graphs:
            for p in group:
                for n,(a,b,x,y,_) in enumerate(edges):
                    assert edges[n-n%17+p[n%17]][:4]==(p[a],p[b],x,y)
            for s in (0,1):
                for i in range(17):
                    labels=[e[2+s] for e in edges if e[s]==i]
                    assert len(labels)==len(set(labels))==36 and min(labels)>0
            for e in edges: print(*e,file=out)
    assert sha256(dest.read_bytes()).hexdigest()==GRAPH
    print('Export matches original run graph SHA256='+GRAPH)
    wit.write_text(' '.join(map(str,WITNESS))+'\n',encoding='ascii')

if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
