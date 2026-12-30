from math import comb
from itertools import combinations,combinations_with_replacement
poles=list(combinations(range(6),2))+[(0,)+c for c in combinations(range(1,6),2)]
assert len(poles)==25
d=4*2+3*8*len(poles)
for k in range(4):
    j=4+2*k
    assert 2*k-j==-4
    assert 4*j+8*(3*len(poles)-k)==d+8
    print(k,j,4*j,8*k)
print('deg Q, max degree, basis dimension',d,d+8,comb(d+8+20,20))
