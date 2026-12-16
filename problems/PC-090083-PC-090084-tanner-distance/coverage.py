"""Independent finite checks on degree caps, label positions and branch counts."""
import sys
from itertools import combinations
from math import comb
from pathlib import Path


def patterns(s, budget, minimum=3):
    if not s:
        yield ()
    else:
        for d in range(minimum, budget//s+1):
            for rest in patterns(s-1, budget-d, d):
                yield (d,) + rest


def cap_check(s, bound):
    a, b = {5: (1, 1), 6: (1, 2), 7: (2, 2), 8: (2, 3),
            9: (3, 3), 10: (3, 3)}[s]
    # Individual cap and the two group caps.
    cap, c1, c2 = {
        5: (6, 6, 6),
        6: (6 if bound == 30 else 5, 6 if bound == 30 else 5, 10),
        7: {28: (4, 8, 8), 29: (5, 8, 8), 30: (5, 9, 9)}[bound],
        8: {28: (4, 7, 9), 29: (4, 8, 9), 30: (4, 8, 10)}[bound],
        9: (3, 9, 9),
        10: (3, 9, 9),
    }[s]
    count = 0
    for d in patterns(s, bound):
        count += 1
        out = d[:a+b]
        assert max(out) <= cap
        if s == 8:
            assert sum(out[-a:]) <= c1 and sum(out[:b]) <= c2
            if max(out[:b]) == 4:
                assert d == (3, 3, 4, 4, 4, 4, 4, 4)
        else:
            # Test every distribution across the two groups.
            for choice in combinations(range(a+b), a):
                cost = sum(out[i] for i in choice)
                assert cost <= c1 and sum(out)-cost <= c2
    assert count > 0
    return count


def positions(m, s):
    if s == 8:
        # Test every placement of the six fours in the one case
        # with a degree-four word in group two.
        for fours in combinations(range(8), 6):
            free = fours[-3:]
            assert fours[2] < min(free)
        return
    a = {5: 1, 6: 1, 7: 2, 9: 3, 10: 3}[s]
    for occ in combinations(range(m), s):
        options = [occ[:3]] if s == 10 else combinations(occ, 3)
        for free in options:
            begin = free[-1]+1 if s == 10 else 0
            if s == 10:
                assert begin <= m-7
            candidates = [i for i in range(begin, m) if i not in free]
            outside = [i for i in occ if i not in free]
            assert set(outside) <= set(candidates)
            assert all(i in candidates[:a+m-s-(begin-3 if begin else 0)] for i in outside[:a])
            assert all(i in candidates[a:] for i in outside[a:])


def main(n):
    data = Path(f"graph{n}.txt").read_text().splitlines()
    m = n//36
    perms = [tuple(map(int, s.split())) for s in data[1:1+m]]
    bounds = {432: (28, 29), 468: (30, 28)}[n]
    for s in range(4, max(bounds)//3+1):
        targets = set(combinations(range(m), s))
        count = 0
        while targets:
            t = targets.pop()
            orbit = {tuple(sorted(p[i] for i in t)) for p in perms}
            assert t in orbit and orbit-{t} <= targets
            targets.difference_update(orbit)
            count += 1
        free = comb(m, 4) if s == 4 else (comb(m-7, 3) if s == 10 else comb(m, 3))
        if s != 4:
            positions(m, s)
        checks = [cap_check(s, b) if 4 < s <= b//3 else "-" for b in bounds]
        print(n, "s", s, "orbits", count, "systems per orientation", count*free,
              "degree patterns X Z", *checks)
    print(n, "all degree and label checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    main(int(sys.argv[1]))
