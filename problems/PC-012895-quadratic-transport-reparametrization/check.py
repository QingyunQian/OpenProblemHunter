# SPDX-License-Identifier: Apache-2.0
"""Check the intertwiner on every basis vector, Gaussian integers only."""
from collections import defaultdict
L=8
marks=(0,4)
def swap(k,i,j):
    return k^((1<<i)|(1<<j)) if ((k>>i)^(k>>j))&1 else k
def apply_D(v,i): # invariant plus odd split for each neighboring exchange
    a,b,c=defaultdict(complex),defaultdict(complex),defaultdict(complex)
    j=(i+1)%L
    m=next((x for x in marks if (i in (x,x+1)) != (j in (x,x+1))),None)
    for k,t in v.items():
        y=swap(k,i,j)
        if m is None:
            a[y]+=2*t
        else:
            P=lambda z:swap(z,m,m+1)
            w=P(swap(P(k),i,j))
            a[y]+=t; a[w]+=t
            b[y]+=t; b[w]-=t
            c[P(y)]+=1j*t; c[P(w)]-=1j*t
    return a,b,c
def ham(v,cs):
    ans=defaultdict(complex)
    for i in range(L):
        for coef,s in zip(cs,apply_D(v,i)):
            for k,t in s.items():ans[k]+=coef*t
    return ans
def U(v):
    for j in marks:
        r=defaultdict(complex)
        for k,t in v.items():
            r[k]+=2*t
            r[swap(k,j,j+1)]+=1j*t
        v=r
    return v
for k in range(1<<L):
    v={k:1}
    left=ham(U(v),(3,3,4))
    right=U(ham(v,(3,5,0)))
    assert all(left[j]==right[j] for j in set(left)|set(right))
print('all 256 basis vectors agree at lambda=4/3, g=2/3')
