"""Finite regression tests for the component-aware leaf bound."""
from math import comb
from itertools import product

def leaves(h,b):
    return sum(comb(h,j) for j in range(min(h,b)+1))

prev=[1]*10
for h in range(1,301):
    cur=[1]+[prev[j-1]+prev[j] for j in range(1,10)]
    assert cur==[leaves(h,j) for j in range(10)]
    assert cur[2]==1+h*(h+1)//2
    assert cur[1]==1+h
    prev=cur
print("two free components at depths 0,1,2,4,8,16,32")
print([leaves(h,2) for h in (0,1,2,4,8,16,32)])
for h in range(12):
    for b in range(4):
        assert leaves(h,b)==sum(sum(word)<=b for word in product([0,1],repeat=h))
print("prefix padding and recursion checks passed")
