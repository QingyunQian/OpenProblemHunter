# SPDX-License-Identifier: Apache-2.0
"""Rational on-shell example at the proposed NMHV pole and inverse-soft checks."""
import sympy as S
from itertools import combinations,permutations
def col(x,y):
    return S.Matrix([x,y])
def bracket(x,y):
    return x[0]*y[1]-x[1]*y[0]
a={i:col(1,i) for i in range(1,17)}
def ab(i,j):
    return bracket(a[i],a[j])
def mhv(order):
    return 1/S.prod(ab(i,j) for i,j in zip(order,order[1:]+order[:1]))
# channel (2,5) shifting 5 and 4
A=ab(2,4)/ab(2,5)/ab(5,4)*mhv([1,2,3,4])
assert A==mhv([1,2,5,3,4])+mhv([1,2,3,5,4])
a5={i:col(1,S.Symbol("r"+str(i))) for i in range(1,6)}
a,a5backup=a5,a
A=ab(2,4)/ab(2,5)/ab(5,4)*mhv([1,2,3,4])
assert all(S.cancel(A/mhv([1]+list(rest))).subs(a[4][1],a[2][1])==0 for rest in permutations(range(2,6)))
print("MHV shuffle works, no signed single PT")
a=a5backup
h=S.Symbol("h")
b={i:col(i*i+3*i+2,i**3-i+4) for i in range(1,17)}
b[9][1]=h
def total(ids,data):
    return sum((a[i]*data[i].T for i in ids),S.zeros(2))
# reserve 14 and 15 for momentum conservation
sol=-S.Matrix.hstack(a[14],a[15]).inv()*total(list(range(1,14))+[16],b)
b[14],b[15]=sol[0,:].T,sol[1,:].T
assert total(range(1,17),b).expand()==S.zeros(2)
def absorb(data,i,r,j):
    out=data.copy()
    out[i]+=ab(r,j)/ab(i,j)*data[r]
    out[j]+=ab(i,r)/ab(i,j)*data[r]
    del out[r]
    return out
def Z(data,k):
    mu=sum((ab(i,k)*data[i] for i in data if i<k),col(0,0))
    return a[k].col_join(mu)
def det(data,ids):
    return S.expand(S.Matrix.hstack(*(Z(data,i) for i in ids)).det())
bprime=absorb(b,2,16,14)
assert total(bprime,bprime).expand()==S.zeros(2)
five=[1,4,7,10,13]
brackets=[det(bprime,t) for t in combinations(five,4)]
F=det(b,[1,4,7,10])
def coeff(i,j):
    v={k:col(0,0) for k in range(1,16)}
    v[i],v[j]=col(1,0),col(0,1)
    return det(v,[1,4,7,10])
assert coeff(2,8)==ab(1,2)*ab(4,7)*ab(8,10)
assert coeff(5,9)==ab(1,4)*ab(5,7)*ab(9,10)
G=sum(coeff(2,j)*bracket(b[16],b[j]) for j in range(1,10) if j!=2)
assert S.expand(ab(2,14)*brackets[0]-ab(2,14)*F-ab(16,14)*G)==0
root=S.solve(brackets[0],h)[0]
values=[f.subs(h,root) for f in brackets]
print("simple pole at h =",root,"five minors:",values)
assert values[0]==0 and all(values[1:]) and brackets[0].diff(h)!=0
assert values[1]*ab(9,10)!=0
# Adjacent removals of all nonseed labels leave the seed twistors unchanged.
active=list(range(1,16))
work=bprime
for r in [2,3,5,6,8,9,11,12,14,15]:
    k=active.index(r)
    work=absorb(work,active[k-1],r,active[(k+1)%len(active)])
    active.remove(r)
    assert [det(work,t) for t in combinations(five,4)]==brackets
print("ten adjacent inverse-soft removals preserve the five minors")
