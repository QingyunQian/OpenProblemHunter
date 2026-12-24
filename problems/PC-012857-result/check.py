# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
# Independent geometric resets. Observe whether the first mode index is odd.
for d in [2,4,8,16]:
    def mass(p,k):return p*(1-p)**k
    p,q=F(1,2),F(2,3)
    for a,b in [(d,None),(None,d),(d,d)]:
        left=sum(mass(p,k) for k in range(a)) if a else 1
        right=sum(mass(q,k) for k in range(b)) if b else 1
        odd=sum(mass(p,k) for k in range(1,a,2)) if a else F(1,3)
        assert odd*right/(left*right)==F(1,3)
        assert left*right==(1-(1-p)**a if a else 1)*(1-(1-q)**b if b else 1)
    print(d,"odd probability 1/3 in all three cuts")
