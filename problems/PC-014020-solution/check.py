# SPDX-License-Identifier: Apache-2.0
from itertools import product
from collections import Counter

# Every entry of an open two-turn amplitude tensor, including the
# setting and final private-memory index. A common 1/2 is suppressed.
bits = range(2)
def visit(x, j, out, n, inp, m):
    # H on carrier, CNOT into memory, then a controlled phase and X.
    h = out ^ x
    if n != (m ^ h):
        return 0
    return (-1)**(h*inp) * (1j)**((j+x)*n*h)

def amp(x, m, a, b, c, d, n, alt):
    def first(r):
        # private memory frame |m> -> i^m |1-m>
        if alt:
            return (1j)**(1-r)*visit(x,0,b,1-r,a,m)
        return visit(x,0,b,r,a,m)
    def last(r):
        if alt:
            return (-1j)**(1-r)*visit(x,1,d,n,c,1-r)
        return visit(x,1,d,n,c,r)
    return sum(last(r)*first(r) for r in bits)
count = 0
for row in product(bits,repeat=7):
    assert amp(*row, True) == amp(*row, False)
    count += 1
print("equal open amplitude entries",count)
# Only the private program randomization experiment can separate one and two reads.
for x in bits:
    assert (x != x) is False
assert sum(a != b for a,b in product(bits,repeat=2)) == 2
print("private test, disagreement for fair independent draws = 1/2")
def targets(x,y,z):
    return ((1-y)*z,(1-z)*x,(1-x)*y)
for j in range(3):
    best = 0
    for v in bits:
        rows = [p for p in product(bits, repeat=3) if p[j]==v]
        best += max(Counter(targets(*p)[j] for p in rows).values())
    assert best == 6
    print("first party",j,"optimal correct guesses out of eight",best)
