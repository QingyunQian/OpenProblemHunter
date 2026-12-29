"""Exact distribution check for the rank-one variant in strips.md.

Two unknown vertices each have 24 incident nonzero binary columns of
dimension two and share one outside neighbor. The shared incidence
exercises propagation of the first solution into the second recovery.
All linear maps are represented by tuples of packed row bitmasks.
"""

from fractions import Fraction


def xor(items):
    value = 0
    for item in items:
        value ^= item
    return value


def evaluate(rows, x):
    return sum(((x & r).bit_count() & 1) << i for i, r in enumerate(rows))


def one_step(columns, private, data, index):
    """Enumerate recovery maps and their exact sequential probabilities."""
    for a in private:
        seconds = [b for b in private if columns[a] != columns[b]]
        coeff = Fraction(1, len(private) * len(seconds))
        for b in seconds:
            left = data[index[a]]
            right = data[index[b]]
            inv = {columns[a]: left, columns[b]: right,
                   columns[a] ^ columns[b]: left ^ right}
            yield (inv[1], inv[2]), coeff


def row_dot(rows, vector):
    return xor(row for i, row in enumerate(rows) if vector >> i & 1)


def main():
    # Two unknowns on the same side. Each has 24 incident edges, one shared.
    # Use opposite-side vertices of dimension one. The shared neighbor stays
    # private for the second step after removing the first unknown.
    columns = [1, 2, 3] * 8
    edges = [list(range(24)), list(range(23, 47))]
    data = [1 << i for i in range(47)]
    supports = []
    for cols in edges:
        supports.extend(sum(1 << e for j, e in enumerate(cols) if columns[j] >> k & 1)
                        for k in range(2))
    expected_cost = [Fraction(0)] * 47
    total = Fraction(0)
    count = 0
    for first, p_first in one_step(columns, range(23), data, edges[0]):
        updated = data.copy()
        updated[23] ^= row_dot(first, columns[23])
        for second, p_second in one_step(columns, range(24), updated, edges[1]):
            count += 1
            p = p_first * p_second
            total += p
            inverse = first + second
            for k, support in enumerate(supports):
                assert evaluate(inverse, support) == 1 << k
            for row in (first, second):
                mask = row[0] | row[1]
                for j in range(47):
                    if mask >> j & 1:
                        expected_cost[j] += p
    assert total == 1
    # With an optional C shift of degree one, applying the left inverse
    # ignores shifted data on the unknown vertices in this example.
    min_code_weight = min(sum((j & x).bit_count() % 2 for j in columns)
                          for x in (1, 2, 3))
    gamma = Fraction(min_code_weight - 1, 2) - 1 - 1
    assert max(expected_cost) <= 1 / gamma
    print("Rank-one inverse maps:", count)
    print("Total probability:", total)
    print("Maximum mean block cost per single input:", max(expected_cost))
    print("Proved upper bound per single input:", 1 / gamma)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
