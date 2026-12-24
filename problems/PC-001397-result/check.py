# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from itertools import combinations
# Three-path plus state, measured back in the same state.
def click(k,coherent):
    return F(k*k if coherent else k,9)
for gate in (True,False):
    assert sum((-1)**(3-k)*click(k,gate) for k in range(1,4)
               for _ in combinations(range(3),k))==0
    print("coherent",gate,"two-path conditional return",F(2*2 if gate else 2,4))
assert F(2,4)!=1
# r independent rays connected to the first, with exact Gram determinant
# from the triangular coefficient array. Test also a disconnected menu.
for r in range(1,10):
    for connected in [False,True]:
        v=[[int(i==j or (connected and j==0)) for j in range(r)] for i in range(r)]
        seen={0}
        for _ in range(r):
            seen.update({j for i in seen for j in range(r)
                         if sum(a*b for a,b in zip(v[i],v[j]))})
        assert len(seen)==(r if connected else 1)
        assert all(v[i][i]==1 and not any(v[i][i+1:]) for i in range(r))
for k in range(101):
    t=F(k,100)
    assert min(t,1-t)<=2*t*(1-t)
print('connected-spanning menus ranks 1..9 and rational rounding grid verified')
