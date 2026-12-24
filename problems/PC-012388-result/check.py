def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from fractions import Fraction as F
for n in range(7,15):
    check(32+8*(n-3)<2**n)
    if n>=8:check(16*(n-1)<2**n)
for n in (3,4,5):
    words={s:[u for u in range(1<<(2*n)) if u.bit_count()%2==0 and all(not ((u>>(2*i))&3) or (s>>i)&1 for i in range(n))] for s in range(1<<n)}
    for a,b in product(words,repeat=2):
        if not a&b:check(len({x|y for x in words[a] for y in words[b]})==len(words[a])*len(words[b]))
vals={abs(F(1-i*i,1+i*i)) for i in range(1,200)}
check(len(vals)==199)
print("disjoint words through 5 modes, dimension inequalities and 199 distinct squared-rotation trace magnitudes passed")
for L in range(5,31):
    plaq=[set(range(2*j,2*j+4)) for j in range(L-1)]
    check(all({0,1}.isdisjoint(p) for p in plaq[1:]))
    check(128*(L-1)<4**L)
    if L>=6:check(256*(L-1)<4**L)
print("plaquette incidences and dimensions through 30 rungs")
