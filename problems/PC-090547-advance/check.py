"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Adapted from the Apache-2.0 half sweep in #4919. Last anchor and checks changed.
def tree(leaves):
    # The last leaf stays attached to p. The other leaves end attached to it.
    for j in range(1,len(leaves)):
        z=leaves[j-1]
        yield z,leaves[j]
        for i in range(j-1):
            yield leaves[i],z

def half(n):
    u=n-1
    changes=[n//2]
    while changes[-1]>3:
        changes.append((changes[-1]+2)//2)
    check(changes[-1]==3)
    # Sums 2 and 3, with the sum-4 singleton already generated.
    yield 0,2
    yield 0,2
    yield 0,3
    yield 1,2
    yield 1,0
    yield 2,3
    yield 3,4
    yield 2,3
    yield 0,3
    s=3
    for c in range(4,u+1):
        r=(c+1)//2
        m=c//2+1
        p=c-1-s
        even=(c%2==0)
        check(0<=p<c//2)
        for i in range(c//2):
            if i!=p:
                yield i,c-1-i
        if not even:
            yield r-1,p
        if c==u:
            if not even:
                yield p,s
            check(s==n//2 and p==u-1-s)
            return
        change=c in changes
        # Extend by one right row. When switching, row c stays unanchored.
        yield c,c+1
        if not change:
            yield c,s
        a=c if change else s
        q=c-a
        check(0<=q<r)
        leaves=[i for i in range(r) if i!=p and i!=q]
        if p==q:
            # A boundary with pivot zero on entry and exit requires a small case.
            check(c==4 and r==2)
            yield 1,0
            yield 1,0
        elif even:
            yield from tree(leaves+[p])
            yield q,p
            yield p,q
            for i in leaves:
                yield i,q
        else:
            yield from tree(leaves+[q])
            yield q,p
            yield p,q
            if change:
                yield q,s
                yield q,c
        if change:
            yield s,c
            for j in range(c//2 if even else m,c):
                if j!=s:
                    yield j,s
        s=a

def verify(n):
    u=n-1;r=n//2;p=u-1-r
    unit=[1<<i for i in range(n)]
    rows=unit[:]
    goals={(1<<a)^(1<<(a+h))^(1<<b)^(1<<(b+h))
           for h in range(1,n) for a in range(n-h) for b in range(a+1,n-h)}
    unseen=set(goals);count=0
    def gate(i,j):
        nonlocal count
        check(0<=i<n and 0<=j<n and i!=j)
        rows[i]^=rows[j];unseen.discard(rows[i]);count+=1
    left=list(half(n))
    for i,j in left:gate(i,j)
    def rev(x):return int(format(x,'0%db'%n)[::-1],2)
    target=[rev(x) for x in rows[::-1]]
    first=p+1 if u%2 else p
    leaves=[first]+list(range(p))
    for a,i in enumerate(leaves):
        for j in leaves[a+1:]:gate(j,i)
    gate(0,first)
    for i in range(1,p):
        j=u-i
        gate(i,j);gate(j,i);gate(i,first)
        gate(j,0 if i==1 else j+1)
    gate(u-p,u-p+1);gate(u-p,first)
    slots=[0,u]+list(range(p,u-p+1))
    for i in slots:
        rest=[j for j in slots if j!=i]
        def total(b):
            x=rows[i]
            for k,j in enumerate(rest):
                if b>>k&1:x^=rows[j]
            return x
        # Use a row not yet fixed as pivot if needed.
        for j in slots[slots.index(i):]:
            if j!=i:gate(i,j);gate(j,i);gate(i,j)
            b=next((b for b in range(1<<len(rest)) if total(b)==target[i]),None)
            if b is not None:break
            if j!=i:gate(i,j);gate(j,i);gate(i,j)
        check(b is not None)
        for k,j in enumerate(rest):
            if b>>k&1:gate(i,j)
    check(rows==target)
    for i,j in reversed(left):gate(u-i,u-j)
    check(not unseen and rows==unit)
    return count-len(goals)
for n in list(range(12,42))+[49,50,63,64,83,84]:
    x=verify(n)
    if n in [12,41,63,64,83,84]:print(n,x)
print("PC-90547 passed")
