def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import permutations
from fractions import Fraction as F
from math import factorial
for L in range(4,81):
    rest={(i,j) for i in range(L) for j in range(L)}
    anchors=set()
    for i in range(L//4):
        for j in range(L//4):
            x,y=4*i+1,4*j+1
            anchors.add((x,y))
            rest.remove((x+1,y))
            rest.remove((x+1,y+1))
    check(anchors<=rest and 64*len(anchors)>=L*L)
    todo=[(0,0)]
    rest.remove((0,0))
    while todo:
        x,y=todo.pop()
        for u in [(x-1,y),(x+1,y),(x,y-1),(x,y+1)]:
            if u in rest:
                rest.remove(u)
                todo.append(u)
    check(not rest)
for k in range(1,7):
    orders=list(permutations(range(k)))
    cnt=sum(p==q for p in orders for q in orders)
    check(F(cnt,len(orders)**2)==F(1,factorial(k)))
check(abs(F(1,4)**2-F(1,4)*F(1,2))==F(1,16))
print("connected backbones L=4..80, two-order counts k=1..6, sampling determinant passed")
