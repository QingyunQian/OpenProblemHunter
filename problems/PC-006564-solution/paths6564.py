"""Finite check of the path-to-conjunction lemma in proof.md.
All ordered triples of nonempty distinct-variable terms of width <=2 on
three variables, including repeated terms. All partial assignments and
all choices of path answers. Stop at first reaching two queries.
"""
from itertools import product, combinations
from collections import Counter


def check(formula, fixed, answers):
    state = list(fixed)
    path, groups, flips = [], [], []
    z = [0 if b is None else b for b in fixed]
    seen = 0
    while seen < 2:
        for i, term in enumerate(formula):
            if all(state[j] in (None, b) for j, b in term):
                break
        else:
            return 0
        pos = [k for k, (j, b) in enumerate(term) if state[j] is None]
        if not pos:
            return 0
        path.append(i)
        groups.append(pos)
        flips.append([k for k in pos if answers[term[k][0]] != term[k][1]])
        for k in pos:
            j, b = term[k]
            z[j] = b
            state[j] = answers[j]
        seen += len(pos)

    # Iterate the ordered DNF of transcripts on z.
    for cand in product(range(len(formula)), repeat=len(path)):
        val = z[:]
        coords = set()
        for i, idx in enumerate(cand):
            term = formula[idx]
            if max(groups[i]) >= len(term) or any(val[j] != b for j, b in term):
                break
            coords.update(j for j, _ in term if fixed[j] is None)
            for pos in flips[i]:
                val[term[pos][0]] ^= 1
        else:
            assert tuple(path) == cand
            assert len(coords) >= seen
            return seen
    raise AssertionError("Transcript missing")


terms = [tuple(zip(xs, bs)) for w in (1, 2)
         for xs in combinations(range(3), w) for bs in product(range(2), repeat=w)]
counts = Counter()
for f in product(terms, repeat=3):
    for fix in product((None, 0, 1), repeat=3):
        if fix.count(None) < 2:
            continue
        for ans in product(*[(0, 1) if b is None else (b,) for b in fix]):
            counts[check(f, fix, ans)] += 1
print("Paths by stopped length, 0 denotes fewer than 2 queries")
print(sorted(counts.items()))
