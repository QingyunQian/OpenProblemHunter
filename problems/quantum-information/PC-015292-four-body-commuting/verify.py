"""Finite checks for the four-site counting argument and its hypercube example."""
from itertools import combinations, product


def overlaps():
    for n in range(1, 5):
        pairs = list(combinations(range(n), 2))
        total = surviving = 0
        for edge in product(range(4), repeat=len(pairs)):
            total += 1
            out = [set() for _ in range(n)]
            links = [set() for _ in range(n)]
            arrows = []
            for (a, b), t in zip(pairs, edge):
                if t == 3:
                    links[a].add(b)
                    links[b].add(a)
                elif t:
                    if t == 2:
                        a, b = b, a
                    out[a].add(b)
                    arrows.append((a, b))
            if any(len(out[j] | links[j]) < 2 for j in range(n)):
                continue
            if any(links[b] for _, b in arrows):
                continue
            surviving += 1
            assert not arrows
            # Reachable words under the undirected pair flips.
            words = {0}
            for (a, b), t in zip(pairs, edge):
                if t == 3:
                    words |= {w ^ (1 << a) ^ (1 << b) for w in words}
            assert words == {w for w in range(2**n) if w.bit_count() % 2 == 0}
        print(n, "sites,", total, "graphs,", surviving, "admissible")


def cube():
    vertices = set(range(16))
    edges = [(x, y) for x, y in combinations(vertices, 2) if (x ^ y).bit_count() == 1]
    stars = [{e for e in edges if x in e} for x in vertices]
    squares = []
    for i, j in combinations(range(4), 2):
        mask = (1 << i) | (1 << j)
        for x in vertices:
            if x & mask:
                continue
            face = {x, x | (1 << i), x | (1 << j), x | mask}
            squares.append({e for e in edges if set(e) <= face})
    checks = stars + squares
    assert (len(edges), len(stars), len(squares)) == (32, 16, 24)
    assert all(len(h) == 4 for h in checks)
    assert all(len(a & b) <= 2 for a, b in combinations(checks, 2))
    assert all(len(a & b) % 2 == 0 for a in stars for b in squares)
    for e in edges:
        assert sum(e in h for h in stars) == 2
        assert sum(e in h for h in squares) == 3
    assert max(sum(e in h and f in h for h in checks)
               for e, f in combinations(edges, 2)) <= 2
    print("PASS 32 edge qubits, 16 stars, 24 squares")


if __name__ == "__main__":
    overlaps()
    cube()
