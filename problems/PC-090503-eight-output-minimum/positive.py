"""Verify the prior 56-to-8 upper bound. Each triple spans a seven-point block.
These are bases extracted from QArena's public distill #4 matrix, Apache-2.0.
https://qarena.ai/b/distill/s/4
"""
from itertools import combinations,combinations_with_replacement
from catalog import rank
blocks = [(80,78,9),(28,74,73),(16,36,2),(64,42,29),
          (20,58,1),(24,102,45),(112,8,99),(56,68,65)]
X = []
for a,b,c in blocks:
    X += [a,b,a^b,c,a^c,b^c,a^b^c]
assert len(set(X))==56 and 0 not in X
rows = [127<<(7*i) for i in range(8)]
rows += [sum((x>>i&1)<<j for j,x in enumerate(X)) for i in range(7)]
assert rank(rows)==15
for i,j,k in combinations_with_replacement(range(15),3):
    assert (rows[i]&rows[j]&rows[k]).bit_count()%2 == (i==j==k and i<8)
bad = sum(X[a]^X[b]^X[c]==0 for a,b,c in combinations(range(56),3))
assert bad==224
print('Prior construction verified, 56 sites, rank 15, logical outputs 8, weight-three errors',bad)
with open('positive','w') as out:
    print(-1,0,len(X),*X,file=out)
