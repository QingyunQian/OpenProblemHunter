"""Finite round-trip tests for the repeated-variable switch.

Synthetic conditional cases are chosen to exercise mixed signs and false
earlier terms. This is a test of decoding, not a distributional estimate.
"""
import random
from collections import Counter

rng = random.Random(6563)
R, C, B, L, W, K = 5, 4, 2, 2, 4, 6
zero = (0,) * C
stats = Counter()


def projection():
    P = {}

    def node(u, h):
        s = rng.randrange(R)
        a = [zero if rng.random() < .6 else
             tuple(rng.randrange(2) for _ in range(C)) for _ in range(R)]
        a[s] = None
        a[(s + 1) % R] = zero
        P[u] = tuple(a)
        if h > 1:
            for i in range(R):
                for j in range(C):
                    node(u + ((i, j),), h - 1)

    for k in range(K):
        node((k,), B)
    return P


def read(P, bits, blocked, address):
    b = bits[address[0]]
    for i in range(1, B + 1):
        u = address[:i]
        if u in blocked:
            b = 0
        row, col = address[i]
        v = P[u][row]
        if v is not None:
            b = v[col]
    return b


def free(P, address):
    return all(P[address[:i]][address[i][0]] is None for i in range(1, B + 1))


def leaves(P, k):
    out = []
    for j in range(C):
        u = (k, (P[(k,)].index(None), j))
        out += [u + ((P[u].index(None), i),) for i in range(C)]
    return out


def formulas(P):
    # Opposite signs on copies are inconsistent before editing.
    f = []
    for k in range(K):
        a = leaves(P, k)
        if rng.randrange(2):
            f += [[(a[i], 1), (a[j], 0)] for i, j in
                  [rng.sample(range(len(a)), 2) for _ in range(5)]]
            if rng.randrange(2):
                f.append([(x, 1) for x in a[:4]])
            else:
                f.append([(x, 1) for x in rng.sample(a, W)])
        else:
            f.append([(x, 0) for x in rng.sample(a, rng.randint(1, W))])
    return f


def canonical(P, f):
    fixed = {}
    path = []
    while len(fixed) < W:
        for idx, term in enumerate(f):
            new = {}
            for pos, (addr, b) in enumerate(term):
                k = addr[0]
                assert free(P, addr)
                if fixed.get(k, new.get(k, (None, b))[1]) != b:
                    break
                if k not in fixed:
                    new[k] = (pos, b)
            else:
                assert new
                path.append((idx, new))
                for k, (_, b) in new.items():
                    fixed[k] = 1 - b
                break
        else:
            raise AssertionError("short synthetic path")
    return path


def edit(P, f, path):
    Q, E = P.copy(), {}

    def visit(u, h, A, bit):
        s = P[u].index(None)
        spare = rng.choice([i for i, row in enumerate(P[u]) if row == zero])
        a = list(P[u])
        a[spare] = None
        row = [rng.randrange(2) if bit else 0 for _ in range(C)]
        children = []
        if bit:
            for j in range(C):
                v = u + ((s, j),)
                used = [p for p in A if p[:len(v)] == v]
                if not used:
                    continue
                if h == 1 or len(used) > L**(h - 1):
                    row[j] = 1
                    if h != 1:
                        stats['heavy'] += 1
                else:
                    row[j] = 0
                    children.append(j)
                    visit(v, h - 1, used, bit)
        a[s] = tuple(row)
        Q[u] = tuple(a)
        E[u] = bit, children

    for i, group in path:
        for k, (_, b) in group.items():
            A = [p for p, _ in f[i] if p[0] == k and free(P, p)]
            visit((k,), B, A, b)
    return Q, E


def first(Q, vals, hold, f):
    return next(i for i, term in enumerate(f)
                if all(read(Q, vals, hold, p) == b for p, b in term))


def execute(Q, vals, hold, term, op):
    if op[0] == 'advance':
        for pos, ans in op[1]:
            vals[term[pos][0][0]] = ans
        return
    _, pos, level, bit, columns = op
    p = term[pos][0]
    u, s = p[:level], p[level][0]
    a = list(Q[u])
    a[a.index(None)] = zero
    a[s] = None
    Q[u] = tuple(a)
    if level == 1:
        vals[p[0]] = bit
    else:
        hold.remove(u)
    hold.update(u + ((s, j),) for j in columns)


def record(P, Q, E, path, f):
    Q = Q.copy()
    pending = {(k,) for k in range(K) if (k,) in E}
    vals, hold = [0]*K, set()
    ideal = [E[(k,)][0] if (k,) in E else 0 for k in range(K)]
    ops = []
    for idx, group in path:
        while True:
            i = first(Q, vals, hold, f)
            assert i <= idx
            if i < idx:
                stats["earlier"] += 1
                pos = next(j for j, (p, b) in enumerate(f[i])
                           if read(P, ideal, set(), p) != b)
                p = f[i][pos][0]
                u = next(y for y in pending if p[:len(y)] == y)
            else:
                todo = [y for y in pending if y[0] in group]
                if not todo:
                    op = ('advance', [(pos, 1-b) for pos, b in group.values()])
                    for k in group:
                        ideal[k] = 1 - ideal[k]
                    ops.append(op)
                    execute(Q, vals, hold, f[i], op)
                    break
                u = todo[0]
                pos = next(j for j, (p, b) in enumerate(f[i])
                           if p[:len(u)] == u and free(P, p))
            b, cols = E[u]
            op = ('restore', pos, len(u), b, cols)
            pending.remove(u)
            ops.append(op)
            execute(Q, vals, hold, f[i], op)
            pending.update(hold)
    assert not pending and not hold and Q == P
    return ops


def decode(Q, f, ops):
    # Receives no original addresses, path indices, or unedited board.
    Q = Q.copy()
    vals, hold = [0]*K, set()
    for op in ops:
        i = first(Q, vals, hold, f)
        execute(Q, vals, hold, f[i], op)
    assert not hold
    return Q


for _ in range(1500):
    P = projection()
    f = formulas(P)
    path = canonical(P, f)
    Q, E = edit(P, f, path)
    ops = record(P, Q, E, path, f)
    assert decode(Q, f, ops) == P
    stats["edits"] += len(E)
    stats["recovered"] += 1
print(sorted(stats.items()))
