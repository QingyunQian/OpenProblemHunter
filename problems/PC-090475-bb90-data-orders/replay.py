"""Find one attack per uniform circuit. Simulate the middle cycle and five clean ones."""
from uni import uni, permz, hits
from code90 import *

def probe(P, O):
    i, j = sorted(range(6), key=P.__getitem__)[:2]
    p = mask((xs[i], xs[j]))
    bd = syn(p)

    def ztime(d, t):
        return O[Z[d].index(t)]
    bad = 0
    for d in bits(bd):
        t = next(bits(p & check[d]))
        if ztime(d, t) < P[xs.index(t)]:
            bad |= 1 << d
    if bad in (0, bd):
        w = hits[p][0]
        return (0, w, {t: 3 if bad else 0 for t in bits(w)})
    for target, initial in [(bad, 0), (bd ^ bad, 3)]:
        for w in hits[p]:
            cuts = {t: initial for t in bits(w)}
            for d in bits(target):
                for t in bits(w & check[d]):
                    tt = sorted((ztime(z, t) for z in bits(col[t])))
                    if ztime(d, t) == tt[0 if initial == 0 else -1]:
                        cuts[t] = 1 if initial == 0 else 2
                        break
                else:
                    break
            else:
                return (1, w, cuts)
    if bad.bit_count() != 1:
        return
    d = next(bits(bad))
    for w in hits[p]:
        for t in bits(w & check[d]):
            b = sorted(bits(col[t]), key=lambda z: ztime(z, t))
            if b[1] != d:
                continue
            e = b[0]
            for s in bits((w ^ 1 << t) & check[e]):
                if min((ztime(z, s) for z in bits(col[s]))) == ztime(e, s):
                    cuts = {k: 0 for k in bits(w)}
                    cuts[t] = 2
                    cuts[s] = 1
                    return (2, w, cuts)

def simulate(P, O, rev, w, cuts):
    ev = [0] * 8
    slot = sorted(P)[3 if rev else 1]
    ev[slot + 1] |= 1 << 90
    for t, k in cuts.items():
        k = 3 - k if rev else k
        layers = sorted((O[Z[z].index(t)] for z in bits(col[t])))
        ev[0 if k == 0 else layers[k - 1] + 1] |= 1 << t
    assert sum((x.bit_count() for x in ev)) == 9
    assert all(((P[i] < O[j]) == (P[3 + j] < O[3 + i]) for i in range(3) for j in range(3)))
    assert len(set(P)) == len(set(O)) == 6
    for lo in (0, 3):
        assert len(set(P[lo:lo + 3] + O[lo:lo + 3])) == 6
    low = (1 << 90) - 1
    v = 0
    for cycle in range(6):
        if cycle == 2:
            v ^= ev[0]
        for h in range(7):
            if h in P and v >> 90 & 1:
                v ^= 1 << xs[P.index(h)]
            if h in O:
                j = O.index(h)
                for z in range(45):
                    if v >> Z[z][j] & 1:
                        v ^= 1 << 135 + z
            if cycle == 2:
                v ^= ev[h + 1]
        assert not v >> 135
        v &= low
        if cycle >= 2:
            assert not syn(v) and red(v)
    pair = mask((xs[t] for t in sorted(range(6), key=P.__getitem__, reverse=rev)[:2]))
    assert v == w ^ pair ^ (0 if rev else mask(xs))

def main():
    if not __debug__:
        raise SystemExit('Enable assertions')
    counts = Counter()
    for p, o in uni():
        result = []
        for P, O in [(p, o), (permz(o), permz(p))]:
            for rev in (False, True):
                w = probe(tuple((6 - z for z in P)), tuple((6 - z for z in O))) if rev else probe(P, O)
                if w:
                    result.append((w[0], P, O, rev, w[1], w[2]))
        cost, P, O, rev, w, cuts = min(result, key=lambda r: r[0])
        simulate(P, O, rev, w, cuts)
        counts[cost] += 1
    assert sum(counts.values()) == 8496
    print('All uniform schedules replayed with 9 faults, grouped by repair step', counts)
if __name__ == '__main__':
    main()
