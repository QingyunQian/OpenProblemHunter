"""Independent checks of degree caps, positions and orientation counts."""
from itertools import combinations
from math import comb

PLAN = {
    5: (6, 1, 6, 1, 6),
    6: (5, 1, 5, 2, 9),
    7: (4, 2, 8, 2, 8),
    8: (3, 2, 6, 3, 9),
    9: (3, 3, 9, 3, 9),
}


def patterns(s, budget, minimum=3):
    if not s:
        yield ()
    else:
        for d in range(minimum, budget//s+1):
            for rest in patterns(s-1, budget-d, d):
                yield (d,) + rest


def cap_check(s):
    cap, a, c1, b, c2 = PLAN[s]
    count = 0
    for d in patterns(s, 27):
        count += 1
        out = d[:-3]
        assert len(out) == a+b and max(out) <= cap
        for choice in combinations(range(a+b), a):
            cost = sum(out[i] for i in choice)
            assert cost <= c1 and sum(out)-cost <= c2
    assert count > 0
    return count


def positions(s):
    # After deleting the free labels (and the prefix in the tie case)
    # every compressed outside-label pattern is among these combinations.
    _, a, _, b, _ = PLAN[s]
    starts = range(3,13) if s == 9 else [0]
    for begin in starts:
        n = 18 - (begin or 3)
        unused = 18-s-(begin-3 if begin else 0)
        assert unused == n-a-b
        assert n >= a+b
        for idx in combinations(range(n), a+b):
            assert max(idx[:a]) < a+unused and min(idx[a:]) >= a
    if s == 9:
        for labels in combinations(range(18), 9):
            assert labels[2]+1 in starts


def main():
    cases = {(4,"L")} | {(s,o) for s in PLAN for o in "LR"}
    for left in range(1,10):
        for right in range(1,10):
            # The source count is exact beyond size four. Only the
            # target can be padded in those cases.
            assert any((s == 4 and max(left,right) <= 4) or
                       (s > 4 and ((o == "L" and left == s and right <= s) or
                                   (o == "R" and right == s and left <= s)))
                       for s,o in cases)
    for s in range(4,10):
        count = 0
        if s != 4:
            positions(s)
            count = cap_check(s)
        systems = comb(18,s)*comb(12 if s==9 else 18, 4 if s==4 else 3)
        print("size",s,"systems",systems,"patterns",count)
    print("PASS: coverage")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    main()
