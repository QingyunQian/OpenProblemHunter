"""Small exact checks for the completion and moment arguments in advice.md."""
from collections import Counter
from itertools import product
from math import prod


def active_array(marks, missing):
    return tuple(
        int(missing[x] != i and marks[2*x+i] == j)
        for x, i, j in product(range(2), repeat=3)
    )


def truth(table):
    return tuple(int(all(any(table[4*x+2*i:4*x+2*i+2])
                         for i in range(2))) for x in range(2))


def completions():
    # A missing row index is drawn even if it is discarded. On two rows,
    # XOR by an independent bit is exactly a random permutation.
    laws = {}
    cases = 0
    for target in product(range(2), repeat=2):
        law = [Counter(), Counter()]
        for draw in product(range(2), repeat=8):
            marks, holes, shifts = draw[:4], draw[4:6], draw[6:]
            empty = [None if target[x] else holes[x] for x in range(2)]
            base = active_array(marks, empty)
            assert truth(base) == target
            blocks = []
            for i in range(2):
                final = [(i ^ shifts[x]) if target[x] else holes[x]
                         for x in range(2)]
                table = active_array(marks, final)
                assert truth(table) == (0, 0)
                law[i][table] += 1
                diff = {j for j, (a, b) in enumerate(zip(base, table))
                        if a != b}
                assert len(diff) == sum(target)
                assert all(base[j] == 1 and table[j] == 0 for j in diff)
                blocks.append(diff)
            assert blocks[0].isdisjoint(blocks[1])
            cases += 1
        laws[target] = law
    common = laws[(0, 0)][0]
    assert all(law == common for pair in laws.values() for law in pair)
    assert len(common) == 16 and set(common.values()) == {16}
    print("Direct draws checked:", cases)
    print("Distinct tables in each of the eight completion laws:", len(common))


def multiply(a, b):
    return tuple(sum(a[2*i+k]*b[2*k+j] for k in range(2))
                 for i, j in product(range(2), repeat=2))


def moments():
    # Four Hermitian contractions on one qubit. X and Z do not commute.
    obs = ((0, 1, 1, 0), (1, 0, 0, -1), (1, 0, 0, 0), (0, 0, 0, 1))
    assert multiply(obs[0], obs[1]) != multiply(obs[1], obs[0])
    size = len(obs)
    signs = list(product((-1, 1), repeat=size))
    values = []
    for k in range(1, 5):
        total = 0
        for eps in signs:
            s = tuple(sum(e*b[j] for e, b in zip(eps, obs)) for j in range(4))
            u = (1, 0, 0, 1)
            for _ in range(2*k):
                u = multiply(u, s)
            total += u[0] + u[3]
        paired = 0
        words = 0
        for word in product(range(size), repeat=2*k):
            if any(word.count(i) % 2 for i in range(size)):
                continue
            u = (1, 0, 0, 1)
            for i in word:
                u = multiply(u, obs[i])
            paired += u[0] + u[3]
            words += 1
        assert total == paired * len(signs)
        assert 0 <= paired <= 2 * words
        assert words <= prod(range(1, 2*k, 2)) * size**k <= (2*k*size)**k
        values.append(paired)
    print("Expected traces of powers 2, 4, 6, 8:", values)


if __name__ == "__main__":
    completions()
    moments()
