# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
# Binary coarse record with all likelihoods positive, death by binomial thinning
from math import comb
for N in (1,4,7):
    prior=[F(j+1,36) for j in range(8)]
    tail=sum(prior[N:])
    mean=F(0)
    for z in (0,1):
        m=[F(0)]*8
        low=m.copy()
        for j,p in enumerate(prior):
            for k in range(j+1):
                w=p*F(comb(j,k),2**j)*F(k+1 if z else 8-k,9)
                m[k]+=w
                if j<N:low[k]+=w
        mean+=sum(abs(x-y*sum(m)/sum(low)) for x,y in zip(m,low))
    assert mean<=2*tail
    print(N,mean,"<=",2*tail)
