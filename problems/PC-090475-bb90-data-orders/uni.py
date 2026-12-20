from code90 import *
words = [int(w) for w in open('words')]
hits = {p: [w ^ p for w in words if w & p == p] for p in (mask(pair) for pair in it.combinations(xs, 2))}

def permz(x):
    return x[3:] + x[:3]

def uni():
    for p in it.permutations(range(7), 6):
        pool = [set(range(7)) - set(p[3 * i:3 * i + 3]) for i in range(2)]
        for first in it.permutations(pool[0], 3):
            second = [set((s for s in pool[1] if all(((p[i] < first[j]) == (p[3 + j] < s) for j in range(3))))) for i in range(3)]
            for last in it.product(*second):
                if len(set(first + last)) == 6:
                    yield (p, first + last)
