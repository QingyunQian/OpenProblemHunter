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
