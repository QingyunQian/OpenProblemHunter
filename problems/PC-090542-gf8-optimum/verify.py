"""PC-90542. Run with Python 3.10+ and assertions enabled."""
from itertools import product
from collections import Counter

# The existing upper certificate from the PC-90542 proposal, credited in README.
COLS_M3_29 = [
    "101111001", "110110100", "001011100", "111011111", "111010101",
    "010101001", "011111111", "010101010", "101110100", "000111011",
    "101111101", "101010001", "001010000", "001101000", "100011000",
    "100111001", "000101110", "111001101", "000001011", "001000101",
    "011011110", "000001001", "110111100", "111100110", "010010001",
    "010110011", "110001010", "110100011", "000110110",
]

def check_columns(cols):
    # Least significant coefficient first in each group of three.
    for triple in product(range(9), repeat=3):
        q, r, s = sorted(triple)
        required = 0
        if q < 3 <= r < 6 <= s:
            power = 1 << (q + r - 3)
            while power >= 8:
                power ^= 0b1011 << (power.bit_length()-4)
            required = (power >> (s-6)) & 1
        if sum(y[q] == y[r] == y[s] == '1' for y in cols) % 2 != required:
            return False
    return True

def check_splits():
    # Work directly with all eight labelled multiplicities divided by two.
    halves = [tuple(i for i in range(8) if (i & x).bit_count() % 2 == e)
              for x in range(1,8) for e in (0,1)]
    def compositions(total, length):
        if length == 1:
            yield (total,)
        else:
            for j in range(total+1):
                for rest in compositions(total-j, length-1):
                    yield (j,) + rest
    for n in range(16,29,2):
        passed = Counter()
        for a in compositions(n//2, 8):
            for h in halves:
                k = sum(a[i] > 0 for i in h)
                if k == 0 or sum(a[i] for i in h) < 3 + min(k,3):
                    break
            else:
                smallest = 2 * min(sum(a[i] for i in h) for h in halves)
                assert smallest >= 12
                passed[smallest] += 1
        if passed:
            assert n*(512-n) > 511*(n-24)**2
        print(n, 'surviving projections by smallest half weight', dict(passed))

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    cols = COLS_M3_29
    assert len(set(cols)) == len(cols) == 29
    assert all(len(y) == 9 and set(y) <= set("01") and '1' in y for y in cols)
    assert check_columns(cols)
    assert all(not check_columns(cols[:i]+cols[i+1:]) for i in range(len(cols)))
    print('729 ordered moments and 29 single-deletion controls passed')
    check_splits()
