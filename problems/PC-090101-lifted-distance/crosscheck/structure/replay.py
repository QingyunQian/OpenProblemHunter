"""PC-90101. Check the degree profile with four triples and six quadruples."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
GRAPH_SHA = '36b387a201f5fdb6423f9b9c254be5fd7c977537a0886e5f962baee7c5ad32e3'
MODES = ('XR', 'ZR', 'XL', 'ZL')
if not __debug__:
    raise RuntimeError('Enable Python assertions')


def rotate(m):
    return ((m << 6) & ((1 << 18) - 1)) | (m >> 12)


def schedule():
    pairs = [(i, j) for i, j in combinations(range(14), 2) if (i-j) % 5 == 0]
    assert len(pairs) == 13
    assert all(any(i in s and j in s for i, j in pairs)
               for s in combinations(range(14), 6))
    for tri in range(1 << 18):
        if tri.bit_count() != 4:
            continue
        assert len({tri, rotate(tri), rotate(rotate(tri))}) == 3
        if tri != min(tri, rotate(tri), rotate(rotate(tri))):
            continue
        v = [k for k in range(18) if not (tri >> k) & 1]
        for i, j in pairs:
            yield tri, (1 << v[i]) | (1 << v[j])


def graph_rows(graph):
    data = graph.read_bytes()
    assert sha256(data).hexdigest() == GRAPH_SHA
    raw = [tuple(map(int, line.split())) for line in data.splitlines()]
    assert raw[:2] == [(18, 8, 1), tuple(range(18))] and len(raw) == 1730
    return raw


def control(raw, mode, jobs):
    """Plant one test tag on a known stabilizer. Only the logical tests change."""
    q0, q1 = (2, 866) if mode[0] == 'X' else (866, 2)
    side = int(mode[1] == 'R')
    src = [raw[q0+i][side] for i in range(864)]
    groups = {3: [], 4: []}
    for column in range(2):
        for v in range(18):
            for k in [sum((i >> a & 1) << (3*a+b) for a in range(4))
                      for i in range(1, 16) for b in range(3)]:
                row = [q for q in range(864) if raw[q1+q][column] == v
                       and (raw[q1+q][2+column] & k).bit_count() & 1]
                d = Counter(src[q] for q in row)
                if len(row)==12 and len(d) in groups and len(set(d.values())) == 1:
                    groups[len(d)].append((set(d), row))
    for t, one in groups[4]:
        for (b, two), (c, three) in combinations(groups[3], 2):
            if len(t | b | c) != 10:
                continue
            support = one + two + three
            assert len(set(support)) == 36
            tri = sum(1 << v for v in t)
            quad = sum(1 << v for v in b | c)
            while tri > min(rotate(tri), rotate(rotate(tri))):
                tri, quad = rotate(tri), rotate(quad)
                support = [q // 18 * 18 + (q + 6) % 18 for q in support]
            syn = tag = 0
            for q in support:
                u, v, a, b, t = raw[q0+q]
                syn ^= (a << (12*u)) | (b << (216+12*v))
                tag ^= t
            assert syn == tag == 0
            index = next(i for i, (r, f) in enumerate(jobs)
                         if r == tri and (f & quad) == f)
            fixture = raw.copy()
            pos = q0 + support[0]
            fixture[pos] = raw[pos][:-1] + (raw[pos][-1] ^ 1,)
            return index, ''.join(' '.join(map(str, row))+'\n' for row in fixture).encode()
    raise AssertionError('missing control')


def free_spaces(raw, mode, jobs):
    """Repeat source and target elimination on Python integers, top bit first."""
    q0 = 2 if mode[0] == 'X' else 866
    columns = [[] for _ in range(18)]
    for u, v, a, b, tag in raw[q0:q0+864]:
        if mode[1] == 'R':
            u, v, a, b = v, u, b, a
        columns[u].append((a, (b << (12*v + 8)) | tag))

    def local(block, step):
        assert len(block) == 48
        out = []
        for n, (x, y) in enumerate(block):
            if n % step == 0:
                pivots = {}
            while x and x.bit_length() in pivots:
                a, b = pivots[x.bit_length()]
                x ^= a
                y ^= b
            if x:
                pivots[x.bit_length()] = x, y
            else:
                out.append(y)
        assert len(out) == (24 if step == 6 else 36)
        return out

    restricted = [local(block, 6) for block in columns]
    general = [local(block, 48) for block in columns]

    def extend(mask, blocks, pivots, tag):
        while mask:
            k = mask.bit_length()-1
            mask ^= 1 << k
            for x in blocks[k]:
                while x >= 256 and x.bit_length() in pivots:
                    x ^= pivots[x.bit_length()]
                if x >= 256:
                    pivots[x.bit_length()] = x
                else:
                    tag |= x
        return pivots, tag

    last = None
    for tri, pair in jobs:
        if tri != last:
            common, base = extend(tri, restricted, {}, 0)
            last = tri
        pivots, union_tag = extend(pair, general, common.copy(), base)
        yield len(pivots), union_tag


def summary(mode, content, jobs, raw):
    lines = content.splitlines()
    assert len(lines) == len(jobs) == 13260
    dimensions = iter(free_spaces(raw, mode, jobs))
    total = [0]*3
    for i, line in enumerate(lines):
        ident, tri, pair, rank, nullity, reach, hits, tested, leaves = map(int, line.split())
        assert i == ident and (tri, pair) == jobs[i]
        assert rank + nullity == 168 and min(rank, nullity) >= 0
        assert (rank, reach) == next(dimensions)
        assert 0 <= reach < 256 and hits >= tested >= 0 and leaves >= 0
        for j, field in enumerate((hits, tested, leaves)):
            total[j] += field
    return ' '.join(map(str, [mode, len(lines), *total, sha256(content).hexdigest()]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--graph', type=Path, default=ROOT.parent/'dat')
    ap.add_argument('--quick', action='store_true', help='coverage and planted controls only')
    ap.add_argument('--mode', choices=MODES)
    args = ap.parse_args()
    raw = graph_rows(args.graph)
    jobs = list(schedule())
    assert len(set(jobs)) == len(jobs) == 13260
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'ten_six'
        subprocess.run([os.environ.get('CXX', 'g++'), '-std=c++20', '-O3', '-march=native',
                        str(ROOT/'ten_six.cpp'), '-o', str(exe)], check=True)
        for mode in ([args.mode] if args.mode else MODES):
            idx, fixture = control(raw, mode, jobs)
            args1 = [str(exe), mode, str(idx), str(idx+1)]
            result = subprocess.run(args1, input=fixture, capture_output=True, cwd=tmp)
            assert result.returncode == 5 and b'nonzero tag' in result.stderr
            print(mode, 'planted control detected in system', idx, flush=True)
            if args.quick:
                continue
            proc = subprocess.run([str(exe), mode], input=args.graph.read_bytes(),
                                  stdout=subprocess.PIPE, check=True, cwd=tmp)
            text = summary(mode, proc.stdout, jobs, raw)
            assert text in (ROOT/'totals.txt').read_text().splitlines()
            print(text, flush=True)
    if args.quick:
        print('Schedule and controls passed. Full search skipped.')
    else:
        print('All requested searches finished without a nonzero-tag assignment.')


if __name__ == '__main__':
    main()
