# SPDX-License-Identifier: Apache-2.0
from math import isclose,log
# Each cluster has a shared Pareto amplitude with survival t**(-x)
# above one. All means here are truncated below the pole in moment order.
for x in (.35,.8,1.,1.25,2.5,4.125):
    for copies in ([1],[1,3,5],[7,7,7]):
        weights = [1/(i+2) for i in range(len(copies))]
        s=x*(1-1e-9)
        moment=x/(x-s)
        diagonal = sum(n*w**s*moment for n,w in zip(copies,weights))
        merged = sum((n*w)**s*moment for n,w in zip(copies,weights))
        m=max(copies)
        ratio=merged/diagonal
        assert min(1,m**(s-1))-1e-9 <= ratio <= max(1,m**(s-1))+1e-9
        if min(copies)==m:
            assert isclose(ratio,m**(x-1),rel_tol=2e-8)
        assert isclose((x-s)*merged,x*sum((n*w)**x for n,w in zip(copies,weights)),rel_tol=2e-8)
    print('tail index',x,'7-copy pole ratio',round(ratio,7))
