"""Finite diagnostics for the three-word projection. No global distance claims."""
from itertools import product, groupby
from collections import Counter


def admissible(word):
    runs = [(x, len(list(g))) for x, g in groupby(word)]
    if any(x == '2' and n > 2 for x, n in runs):
        return False
    for i, (x, n) in enumerate(runs):
        if x == '1' and 0 < i < len(runs) - 1:
            left = (i > 1 and runs[i-1][1] == 2)
            right = (i+2 < len(runs) and runs[i+1][1] == 2)
            if n < 1 + left + right:
                return False
    return True


def check_word(word):
    runs = [len(list(g)) for x, g in groupby(word) if x == '2']
    surplus = word.count('2') - word.count('1')
    h = runs[1:-1].count(2)
    assert surplus <= 3 - h
    a, b = (sum(s == t == x for s, t in zip(word, word[1:])) for x in '21')
    assert a <= h + 2
    assert abs(a - b - surplus) <= 1
    return a


def make_words(rows):
    # -1 is special. Each ordinary row continues one of the three tracks.
    for track in range(3):
        word = ['1']
        for i in rows:
            if i == track:
                assert word[-1] == '1'
                word[-1] = '2'
            else:
                if i == -1:
                    word.append('2')      # auxiliary label
                word.append('1')
        yield ''.join(word)


def rank(rows):
    pivots = {}
    for r in rows:
        while r:
            j = r.bit_length()
            if j not in pivots:
                pivots[j] = r
                break
            r ^= pivots[j]
    return len(pivots)


def check_chain(length):
    # A cyclic all-special chain with a third ordinary row at every vertex.
    # It is a stabilizer state, used to check the projection, not a code example.
    def p(i):
        return 1 << (7 * (i % length))

    def a(i, j):
        return p(i) << (1+j)

    def u(i, j):
        return p(i) << (4+j)

    def tracks(f, i):
        return sum(f(i, j) for j in range(3))

    xr, zr = [], []
    for i in range(length):
        zr.extend([p(i) + p(i+1) + tracks(a, i), p(i) + tracks(u, i)])
        for j in range(3):
            xr.append(p(i) + u(i, j) + a(i-1, j) + a(i, j))
            zr.append(a(i, j) + u(i, j) + u(i+1, j))
    assert all((x & y).bit_count() <= 1 for k, x in enumerate(xr) for y in xr[:k])
    assert all((x & z).bit_count() % 2 == 0 for x in xr for z in zr)
    assert all(sum(bool(z & (1 << i)) for z in zr) >= 2 for i in range(7 * length))
    assert (rank(xr), rank(zr)) == (3 * length, 4 * length)
    for i in range(length):
        assert all(((x & (p(i) + tracks(u, i))).bit_count() % 2) == 0 for x in xr)
    print('cyclic state', length, 'sites', 7 * length, 'ranks', rank(xr), rank(zr))


def main():
    count = 0
    for n in range(17):
        for s in product('12', repeat=n):
            if admissible(s):
                check_word(''.join(s))
                count += 1
    print('admissible words through length 16', count)
    stats = Counter()
    for n in range(1, 9):
        for rows in product(range(-1, 3), repeat=n):
            if any(i == j and i != -1 for i, j in zip(rows, rows[1:])):
                continue
            words = list(make_words(rows))
            assert sum(w.count('2') - w.count('1') for w in words) == -3
            interfaces = sum((i == -1) != (j == -1) for i, j in zip(rows, rows[1:]))
            full22 = sum(sum(i == j == '2' for i, j in zip(w, w[1:])) for w in words)
            assert full22 >= interfaces
            stats['track patterns'] += 1
            trimmed = [w[1:-1] for w in words]
            if all(admissible(w) for w in trimmed):
                assert interfaces <= sum(check_word(w) for w in trimmed) + 6
                stats['passing spacing'] += 1
    print('through 8 rows', dict(stats))
    for length in (5, 9, 17, 33, 65):
        check_chain(length)
    print('OK')


if __name__ == '__main__':
    main()
