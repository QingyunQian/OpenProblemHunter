# SPDX-License-Identifier: Apache-2.0
"""Two independent witness generators. Neither is loaded by the checker."""
from fractions import Fraction
import json
import sys

STEPS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def output(obj):
    print(json.dumps(obj, separators=(',', ':')))


def header(n, bound):
    output(dict(format='saw-cover-v1', states=n, upper=[bound.numerator, bound.denominator],
                strict=False, improve=False))


def transform(x, y, t):
    if t >= 4:
        y = -y
    for _ in range(t % 4):
        x, y = -y, x
    return x, y


def trap(d, obstacles):
    cells = {d}
    todo = [d]
    while todo:
        x, y = todo.pop()
        for a, b in STEPS:
            z = (x + a, y + b)
            if z in cells or z in obstacles:
                continue
            cells.add(z)
            if len(cells) > 8:  # optional search heuristic in this generator
                return None
            todo.append(z)
    return {'trap': sorted(cells)}


def history(k):
    # State keys are ORDERED histories. The verifier needs only their sets.
    states = [()]
    index = {(): 0}
    rows = []
    for old in states:
        occupied = ((0, 0),) + old
        arcs = []
        for d in STEPS:
            if d in old:
                arcs.append(None)
                continue
            pocket = trap(d, occupied)
            if pocket:
                arcs.append(pocket)
                continue
            nxt, t = min((tuple(transform(x - d[0], y - d[1], g)
                                for x, y in occupied[:k]), g) for g in range(8))
            if nxt not in index:
                index[nxt] = len(states)
                states.append(nxt)
            arcs.append([index[nxt], t])
        rows.append(arcs)
    matrix = [[a[0] for a in row if isinstance(a, list)] for row in rows]

    def advance(v):
        return [sum(v[j] for j in row) for row in matrix]

    v = [1] * len(states)
    for _ in range(30):
        v = [u + 1 for u in advance(v)]
    header(len(states), max(Fraction(a, b) for a, b in zip(advance(v), v)))
    for key, w, row in zip(states, v, rows):
        output(dict(seen=key, weight=[w, 1], step=row))


def scale(n):
    # Every index is reachable by going east. N and S reset to state 1.
    # States 1 through 97 remember increasing stretches of the eastward run.
    header(n, Fraction(3))
    output(dict(seen=[], weight=[4, 3], step=[[1, 0], [1, 3], [1, 2], [1, 1]]))
    for i in range(1, n):
        east = i + 1 if i + 1 < n else 1
        marks = [[-x, 0] for x in range(1, i + 1)] if i <= 97 else [[-1, 0]]
        output(dict(seen=marks, weight=[1, 1], step=[[east, 0], [1, 3], None, [1, 1]]))


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] not in {'history', 'scale'} or int(sys.argv[2]) < 2:
        sys.exit('python3 -I make_cover.py (history|scale) INTEGER>=2')
    (history if sys.argv[1] == 'history' else scale)(int(sys.argv[2]))
