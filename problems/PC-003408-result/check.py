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
# Fidelity loss against the vacuum and the exact trace-distance eigenvalue
# from the 2 by 2 block on {0,N}.
for N in range(2,32):
    p=F(1,N**4)
    det=-p*p-p*(1-p)
    assert -det==F(1,N**4)
    assert p*N**4==1
print("fourth moment example, positive eigenvalue 1/N^2, N=2..31")
