"""Replay and audit the left-source searches for PC-90088 through weight 35."""
import argparse
from hashlib import sha256
from itertools import combinations
from math import comb
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
DIGEST = 'fe41caca55364d0bf1b0315ba87ecd6b4fc4e8ede3a0b31dae78c431a9620f6d'
if not __debug__:
    raise RuntimeError('Enable assertions')


def partitions(n, budget=35, cap=35):
    if n == 0:
        yield ()
        return
    for d in range(3, min(cap, budget - 3*(n-1)) + 1):
        for part in partitions(n-1, budget-d, d):
            yield (d,) + part


def coverage():
    # Check the complete exterior degree schedules against integer partitions.
    profiles = {n: {p[4:] for p in partitions(n)} for n in range(5, 9)}
    assert all(d <= 7 for d, in profiles[5])
    assert all(a <= 5 or (a == 6 and b <= 5) for a, b in profiles[6])
    assert all(a <= 5 for a, b, c in profiles[7])
    assert {p for p in profiles[8] if p[0] > 4} == {(5, 3, 3, 3), (5, 4, 3, 3)}
    assert {p for p in partitions(8) if p[4] > 4} == {
        (5,)*5+(3,)*3, (6,)+(5,)*4+(3,)*3, (5,)*5+(4, 3, 3)}
    sites = range(13)
    pairs = [(i, j) for j in range(1, 12) for i in range(j)]
    assert len(pairs) == 66
    assert {(i, j, k) for i, j in pairs for k in sites if k > j} == set(combinations(sites, 3))
    placed = set()
    table = set()
    for j in range(1, 11):
        table.update((i, j) for i in range(j))
        for k in range(j+2, 13):
            for a, b in table:
                placed.add((a, b, j+1, k))
    assert placed == set(combinations(sites, 4)) and len(table) == 55
    # Pair of triples versus a quintet and a word of weight three or four.
    table = list(combinations(sites, 2))
    assert len(table) == 78
    for weight in (3, 4):
        marked = [(a, b, j, k) for k in sites for j in sites if j != k
                  for a, b in table if k not in (a, b) and j not in (a, b)
                  and (weight == 4 or b < j)]
        expected = set()
        for four in combinations(sites, 4):
            for k in four:
                rest = tuple(i for i in four if i != k)
                for j in (rest if weight == 4 else (max(rest),)):
                    a, b = (i for i in rest if i != j)
                    expected.add((a, b, j, k))
        assert len(marked) == len(expected) == (2860 if weight == 3 else 8580)
        assert set(marked) == expected


def dimensions(path):
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    raw = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
    assert raw[0] == (17, 2) and len(raw) == 18 + 2*612
    assert raw[1:18] == [tuple((i+j) % 17 for i in range(17)) for j in range(17)]
    free = sorted({min(sum(1 << p[x] for x in f) for p in raw[1:18])
                   for f in combinations(range(17), 4)})
    assert len(free) == comb(17, 4)//17 == 140
    for name, start in (('X', 18), ('Z', 630)):
        vertices = [[] for _ in range(17)]
        for u, v, a, b, _ in raw[start:start+612]:
            vertices[u].append((a, (a << (9*u)) | (b << (153+9*v))))
        assert all([x[0] for x in source] == [x[0] for x in vertices[0]]
                   for source in vertices)
        dp = [[0]*512 for _ in range(8)]
        dp[0][0] = 1
        for label, _ in vertices[0]:
            for d in range(7, 0, -1):
                for x, count in enumerate(dp[d-1]):
                    dp[d][x ^ label] += count
        assert [row[0] for row in dp] == [1, 0, 0, 48, 180, 720, 3720, 15840]
        dims = []
        for mask in free:
            pivots = {}
            for u, block in enumerate(vertices):
                if mask >> u & 1:
                    for _, x in block:
                        while x and (x & -x) in pivots:
                            x ^= pivots[x & -x]
                        if x:
                            pivots[x & -x] = x
            dims.append(144-len(pivots))
        yield name, dims


def audit(stage, dims, summary, details):
    size, inserts, queries = ((7, 140*13*948, 140*(13*4668+66*948**2))
                             if stage == 'small' else (8, 140*(55*228**2+78*48**2),
                                   140*(55*228**2+13*12*228*720)))
    assert len(details) == 280
    expected = ['sector bound size src systems max_dim active_matches assignments at_or_below next_weight inserts queries']
    for name in 'XZ':
        part = sorted([list(map(int, e.split()[2:])) for e in details
                       if e.startswith(f'{name}L {size} ')])
        assert [r[0] for r in part] == list(range(140))
        assert [r[1] for r in part] == dims[name]
        assert all(matches >= 0 and visits == matches * (1 << dim) and hits == 0 and 0 <= boundary <= visits
                   for _, dim, matches, visits, hits, boundary in part)
        totals = [sum(r[i] for r in part) for i in range(2, 6)]
        expected.append(' '.join(map(str, [name, 35, size, 'L', 140, max(dims[name]),
                                           *totals, inserts, queries])))
    assert expected == summary.splitlines()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--graph', type=Path, default=ROOT/'graph612.txt')
    ap.add_argument('--quick', action='store_true', help='audit schedules, ranks and records only')
    args = ap.parse_args()
    coverage()
    os.environ.setdefault('OMP_NUM_THREADS', '2')
    with TemporaryDirectory() as td:
        graph = args.graph.resolve()
        if not graph.exists():
            graph = Path(td)/'graph612.txt'
            subprocess.run([sys.executable, '-IS', str(ROOT/'graph.py'), str(graph),
                            str(Path(td)/'witness.txt')], check=True)
        dims = dict(dimensions(graph))
        for stage in ('small', 'eight'):
            summary = (ROOT/(stage+'.txt')).read_text()
            details = (ROOT/(stage+'.trace')).read_text().splitlines()
            audit(stage, dims, summary, details)
            if not args.quick:
                exe = Path(td)/stage
                subprocess.run([os.environ.get('CXX', 'g++'), '-std=c++20', '-O3',
                                '-march=native', '-fopenmp', '-Wall', '-Wextra',
                                str(ROOT/(stage+'.cpp')), '-o', str(exe)], check=True)
                proc = subprocess.run([str(exe), str(graph)], check=True, capture_output=True, text=True)
                assert proc.stdout == summary and sorted(proc.stderr.splitlines()) == sorted(details)
            print(summary, end='', flush=True)
    print('Schedule, ranks and records passed. Searches skipped.' if args.quick else
          'PASS left-source counts 1 through 8. For these counts, no logical of weight at most 35 in either sector.')


if __name__ == '__main__':
    main()
