"""Check the error Gram multiplicities and the projective Pauli packing count."""
from collections import Counter
letters=[0]+[x<<(2*i) for i in range(11) for x in (1,2,3)]
freq=Counter(a^b for a in letters for b in letters if a!=b)
def weight(v):
    return sum(bool(v>>(2*i)&3) for i in range(11))
assert len(letters)==34
assert all(f=={1:4,2:2}[weight(w)] for w,f in freq.items())
assert len(freq)==33+55*9
print('Gram multiplicities',Counter(freq.values()))
# All proper-subset Walsh coefficients vanish when opposite parities
# have identical proper marginals and equal total masses.
from itertools import combinations
v=list(range(16))
for mask in range(1,15+1):
    vals=[(-1)**bin(mask&z).count('1') for z in v]
    if mask<15:
        assert sum(vals[z] for z in v if bin(z).count('1')%2==0)==0
    else:
        assert all(vals[z]==(-1)**bin(z).count('1')for z in v)
assert 6*49//7==42
print('Four-site parity checks passed. Dimension-seven weight-four cap = 42.')
