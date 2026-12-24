# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from math import comb
for name, law in [('endpoint',[(F(4,5),F(1)),(F(1,5),F(0))]),
                  ('optimizer',[(F(1,2),F(1,4)),(F(1,2),F(3,4))])]:
    rho = sum(w*t for w,t in law)
    for m in range(2,33):
        probs = [sum(w*comb(m,k)*t**k*(1-t)**(m-k) for w,t in law)
                 for k in range(m+1)]
        assert sum(probs)==1
        assert sum(k*v for k,v in enumerate(probs)) == m*rho
        pair = sum(k*(k-1)*v for k,v in enumerate(probs))/(m*(m-1))
        assert pair == rho**2*F(5,4)
    print(name, 'density',rho,'joint',pair,'block sizes 2..32')
for occupied in (False,True):
    values = []
    for m in [1,4,16,64]:
        wts = [(t,(t if occupied else 1-t)**m) for w,t in law]
        posterior = sum(t*p for t,p in wts)/sum(p for t,p in wts)
        values.append(float(posterior))
    print('observed bit',int(occupied),'posterior predictions',values)
    assert abs(posterior-(F(3,4) if occupied else F(1,4))) < F(1,10**28)
