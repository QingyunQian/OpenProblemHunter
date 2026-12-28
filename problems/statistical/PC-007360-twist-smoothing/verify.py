"""Enumerate a local trit and check all 3 by 3 by 2 tilings."""
from itertools import product
from collections import Counter

D=set(product(range(3),range(3),range(2)))

def match(A):
    if not A:
        yield frozenset()
    else:
        a=min(A)
        for i in range(3):
            b=tuple(x+(j==i) for j,x in enumerate(a))
            if b in A:
                for sub in match(A-{a,b}):
                    yield sub|{(a,b)}

def twist(T):
    horizontal=[]
    for a,b in T:
        if a[2]==b[2]:
            sign=(-1)**sum(a)
            horizontal.append((a[2],{a[:2],b[:2]},sign*(b[0]-a[0]),sign*(b[1]-a[1])))
    value=sum(x*v-u*y for z,B,x,y in horizontal for w,C,u,v in horizontal if z>w and B&C)
    assert value%4==0
    return value//4

T=list(match(D))
assert Counter(map(twist,T))=={-1:1,0:227,1:1}
print(len(T),"tilings, twist counts",sorted(Counter(map(twist,T)).items()))
cube=set(product(range(2),repeat=3))
for a in sorted(cube):
    if a[2]:
        continue
    A=cube-{a,tuple(1-i for i in a)}
    B=list(match(D-A))
    X,Y=list(match(A))
    if B:
        values=[twist(Z|X)-twist(Z|Y) for Z in B]
        assert len(set(values))==1 and abs(values[0])==1
        print("omitted",a,tuple(1-i for i in a),"exteriors",len(B),"signed change",values[0])
assert any(list(match(D-(cube-{a,tuple(1-i for i in a)}))) for a in cube)
