# SPDX-License-Identifier: Apache-2.0
# Inner dimension 2, physical dimension 3, outer dimension 2.
from itertools import product
from fractions import Fraction as F
T=((1,1),(0,1),(1,-1))
weights=(1,3,2,1)
delta=F(2,9*5)
for a,b in product(range(-5,6),repeat=2):
    if a==b==0: continue
    masses=[sum((row[i]*weights[2*i+j]*x)**2 for i in range(2)
                for j,x in enumerate((a,b))) for row in T]
    assert F(masses[-1],sum(masses))>=delta
print("120 boundary vectors, failure bound",delta)
