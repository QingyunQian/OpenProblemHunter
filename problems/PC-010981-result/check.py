# SPDX-License-Identifier: Apache-2.0
from itertools import product
def perm(x,first):
    c,a,b,k,u,v=x
    if first and k==0:b,u=u,b
    if not first and k==1:a,v=v,a
    return c,a,b,k,u,v
X=list(product(range(2),repeat=6))
f=[perm(x,True) for x in X]
g=[perm(x,False) for x in X]
assert len(set(f))==len(set(g))==64
assert all((f[i]==g[j])==(g[i]==f[j]) for i in range(64) for j in range(64))
assert sum(a==b for a,b in zip(f,g))==32
assert all((f[i][2]==x[4] if x[3]==0 else g[i][1]==x[5]) for i,x in enumerate(X))
print("64 inputs, unitary cross-term cancellation, overlap 32/64, both signals")
