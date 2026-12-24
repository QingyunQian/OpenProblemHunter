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
# Plug c through C. Inputs (past c,a,b, returned A,B).
Y=list(product(range(2),repeat=5))
def reduced(x,first):
    c,a,b,u,v=x
    _,i,j,k,w,z=perm((c,a,b,c,u,v),first)
    return i,j,k,w,z
for branch in (True,False):
    assert len({reduced(x,branch) for x in Y})==32
    assert all(reduced(x,branch)[2]==x[0] for x in Y)
assert all((reduced(x,True)==reduced(y,False))==
           (reduced(x,False)==reduced(y,True)) for x in Y for y in Y)
for c in (0,1):
    x=(c,0,0,1-c,c)
    assert sum(reduced(x,f)[1-c] for f in (True,False))==1
print('two slots: 32 inputs, preserved control and half-transfer in both sectors')
