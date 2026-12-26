# SPDX-License-Identifier: Apache-2.0
"""Comparison only after the fit. Bern et al., 0803.1465, Eq. (3.13)."""
def compare(p,mon,ans):
    # Order 12 23 34 45 56 61 123 234 345
    T={(6,7,8):1,(2,5,6):-1,(0,3,7):-1,(1,4,8):-1}
    for j,(fac,pos) in enumerate([(-2,8),(2,5)]):
        target={tuple(sorted((*key,pos))):a*fac for key,a in T.items()}
        assert all(int(val)%p==target.get(tuple(m),0)%p for m,val in zip(mon,ans[:,j]))
    print('both complete coefficient vectors agree with the reference modulo',p)
