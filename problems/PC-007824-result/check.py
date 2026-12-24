# SPDX-License-Identifier: Apache-2.0
from itertools import product
from math import sqrt
def tangent(v):
    return {k:sum((1-2*b)*v[k[:j]+(1-b,)+k[j+1:]]
                  for j,b in enumerate(k)) for k in v}
def defect(v):
    d=tangent(v)
    return [(v[k].conjugate()*d[k]).imag for k in v]
K=list(product(range(2),repeat=2))
assert defect(dict(zip(K,[1,-1,1+1j,1+1j])))==[1,-1,1,-1]
def phase(m):
    return (1,1j,-1,-1j)[(m*(m-1)//2)%4]
for n in range(8):
    keys=list(product(range(2),repeat=n))
    v={k:phase(sum(k))*phase(n-sum(k)) for k in keys}
    d=tangent(v)
    if n==2: assert defect(v)[0]==-2
    for b in keys:
        def balanced(w):
            return sum((-1)**sum(i*j for i,j in zip(k,b))*w[k] for k in keys)
        assert balanced(v if sum(b)%2 else d)==0
print('bare defect in C32 and exchange parity through seven photons verified')
basis=[[(1,1),(1,-1)],[(1,1j),(1,-1j)],[(sqrt(2),0),(0,sqrt(2))]]
rows=[]
for pair in basis:
    v={(i,j):sum(pair[b][i]*basis[1][b][j] for b in (0,1)) for i,j in K}
    assert abs(sum(defect(v)))<1e-10
    d=tangent(v)
    def D(i,k):
        return sum((d[i,j]*v[k,j].conjugate()-v[i,j]*d[k,j].conjugate())/(2j)
                   for j in (0,1))
    rows.append([D(0,1).real,-D(0,1).imag,D(0,0).real])
a,b,c=rows
det=sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-c[(i+1)%3]*b[(i+2)%3]) for i in range(3))
assert abs(det)>1e-6
print('first-click obstruction, unnormalized axes',[[round(t,6) for t in r] for r in rows])
