"""Finite checks of the local path argument. Python 3, standard library."""
from collections import Counter
from itertools import combinations, product


def require(ok):
    if not ok:
        raise ValueError("local audit failed")


def local_axes():
    profiles = 0
    for counts in product(range(5), repeat=3):
        a, b, c = counts
        if not (a >= b >= c) or a+b+c > 4:
            continue
        labels = [j for j in range(3) for _ in range(counts[j])]
        synd = [frozenset(i for i, x in enumerate(labels) if x != y) for y in range(3)]
        d, t = synd[:2]
        low = {s for s in (d, t) if len(s) <= 2} | {frozenset()}
        span = {s ^ r for s in low for r in low}
        require(all(len(s) > 2 or s in span for s in synd))
        if len(t) > 2 and len(d) > 1:
            require(counts == (2, 1, 1))
        for i, j in enumerate(labels):
            if frozenset([i]) in synd:
                continue
            p = synd[j]
            if len(p) > 2:
                require(counts == (2, 1, 1) and j != 0)
            if len(p) == 1:
                require(p in synd)
        profiles += 1
    print("sorted label patterns through incidence four", profiles)


def path_audit():
    # u,w are near, a,b,c,d are potentially exchanged remote labels.
    # e,f,g,h are anonymous labels. v, common focal row, never occurs.
    # y,z denote the other endpoints of extra singleton incidences.
    labels = "uwyzabcdefgh"
    near = set("uwyz")
    regular = [frozenset()] + [frozenset(s) for s in labels]
    regular += [frozenset(p) for p in combinations(labels, 2)
                if not (set(p) & near and set(p) & set("abcd"))]

    def triple(t):
        return [frozenset(t + i + j) for i, j in combinations(labels.replace(t, ""), 2)]

    seen = Counter()
    for kind, first, second in [
        ("ordinary", regular, regular),
        ("one_extra", triple("y"), regular),
        ("distinct", triple("y"), triple("z")),
        ("parallel", triple("y"), triple("y")),
    ]:
        for left, right in product(first, second):
            delta = left ^ right ^ set("uw")
            if delta not in (set(), set("ab"), set("abcd")):
                continue
            if delta == set():
                seen[kind, "same"] += 1
                continue
            # When u,w split across parallel sites, both have a nearest
            # pair at the focal row, exposing both remote units in step 1.
            if kind == "parallel" and len(left & set("uw")) == len(right & set("uw")) == 1:
                require(delta == set("ab"))
                require((left | right) - near == delta)
                seen[kind, "creates_units"] += 1
                continue
            require(delta == set("ab"))
            require(kind in ("ordinary", "parallel"))
            triangle, spare = (left, right) if "u" in left else (right, left)
            require(set("uw") <= triangle and delta <= spare and not spare & set("uw"))
            seen[kind, "triangle"] += 1
    require(seen["ordinary", "triangle"] and seen["parallel", "triangle"])
    for key in sorted(seen):
        print(*key, seen[key])

    # At a single-double junction, enforce four distinct rows, at most
    # one near row. The other edge of the single is u. The repeats are a,b.
    single = set("uab")
    cases = Counter()
    for slot in regular + triple("y"):
        r = single ^ slot
        if len(r) != 4 or len(r & near) > 1:
            continue
        require(set("ab") <= r)
        if len(slot) == 1:
            require("u" in r)
            cases["unit"] += 1
        else:
            require(len(slot) == 3 and "u" in slot and "y" in r)
            cases["extra"] += 1
    print("single-double", sorted(cases.items()))

    # Exhaust all masks of changes on a 13-edge trimmed path. Larger m
    # need no such enumeration by the counting inequality in the proof.
    survivors = 0
    for mask in product((0, 1), repeat=12):
        if sum(mask) >= 9 and all(sum(mask[j:j+3]) < 3 for j in range(10)):
            survivors += 1
    require(survivors == 0)
    print("13-edge survivors", survivors)


if __name__ == "__main__":
    local_axes()
    path_audit()
