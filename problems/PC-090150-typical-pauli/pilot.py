"""Exploratory rank tests. No randomness is used by the construction."""
import random
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import construct as c


def random_graph(n, source):
    A = [0]*n
    for i in range(n):
        A[i] = bits = source.getrandbits(i)
        while bits:
            bit = bits & -bits
            A[bit.bit_length()-1] |= 1 << i
            bits ^= bit
    return A


def span(basis, x):
    for v in basis:
        while v:
            i = v.bit_length()-1
            if i not in x:
                x[i] = v
                break
            v ^= x[i]


def main():
    source = random.Random(902015)
    print('n    4 directions    5 directions    7 directions   (40 trials each)')
    for n in [20, 32, 48, 64, 96, 128, 192, 256, 384, 512]:
        passed = [0]*3
        for _ in range(40):
            A = random_graph(n, source)
            a, b, d = [source.getrandbits(n) for _ in range(3)]
            pivots = {}
            for j, x in enumerate((a,b,a^b,d,a^d,b^d,a^b^d), 1):
                if len(pivots) < n:
                    span(c.nullspace(c.constraints(A,x),n), pivots)
                if j in (4,5,7):
                    passed[(4,5,7).index(j)] += len(pivots) == n
        print(n, *passed, flush=True)


if __name__ == '__main__':
    main()
