# SPDX-License-Identifier: Apache-2.0
from math import comb,log
from itertools import combinations
from fractions import Fraction as F
def one(S):
    a=[int((x%12) in S) for x in range(12)]
    C=[[sum(a[(x+i)%12]*a[(x+j)%12] for x in range(12)) for i in range(12)] for j in range(12)]
    for r in (2,3,4,6):
        # all within-mask incidence moments, then binomial inversion
        moments=[sum(sum(all(a[(x+j)%12] for j in subset) for x in range(12))
                     for subset in combinations(range(r),t)) for t in range(r+1)]
        counts=[sum((-1)**(t-k)*comb(t,k)*moments[t] for t in range(k,r+1)) for k in range(r+1)]
        n=[log(r+2*k) for k in range(r+1)]
        y=[log(r+8*k) for k in range(r+1)]
        def cross(w):
            return sum(counts[i]*counts[j]*(n[i]-n[j])*(w[i]-w[j])
                       for i,j in combinations(range(r+1),2))
        pred=cross(y)/cross(n)
        records=[]
        for row in range(12):
            for start in range(0,12,r):
                k=sum(a[(row+start+i)%12] for i in range(r))
                records.append((log(r+2*k),log(r+8*k)))
        mx=sum(x for x,y in records)/len(records)
        my=sum(y for x,y in records)/len(records)
        fit=sum((x-mx)*(y-my) for x,y in records)/sum((x-mx)**2 for x,y in records)
        assert abs(pred-fit)<1e-12
        print(S,r,counts,"pred %.10f fit %.10f"%(pred,fit))
    return C
assert one([0,1,4,6])==one([0,1,3,7])
