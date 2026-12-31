"""Exact pointed braiding and primitive-shift tests."""
from itertools import product

A = tuple(product(range(3), repeat=2))
zero = (0,0)


def add(a,b):
    return tuple((x+y)%3 for x,y in zip(a,b))


def B(a,b):
    return sum(x*y for x,y in zip(a,b)) % 3


def R(a,b):
    return 2*B(a,b)%3


def X(a):
    return -a[1]%3, a[0]


def Y(a):
    return -a[0]%3, -a[1]%3


def label(a,i,j):
    for _ in range(i%4):
        a = X(a)
    return Y(a) if j%2 else a


for a in A:
    assert X(Y(a)) == Y(X(a))
    assert X(X(a)) == Y(a)
    assert a == zero or (B(a,a) != 0 and Y(a) != a)
    if a != zero:
        assert sorted(B(a,b) for b in A) == [0]*3 + [1]*3 + [2]*3
    for i,j in product(range(4),range(2)):
        physical = label(a,-i,-j)
        assert label(physical,i+1,j) == X(a)
        assert label(physical,i,j+1) == Y(a)
    for b in A:
        assert (R(a,b)+R(b,a))%3 == B(a,b)
        assert R(X(a),X(b)) == R(Y(a),Y(b)) == R(a,b)
        assert R(add(a,b),add(a,b)) == (R(a,a)+R(b,b)+B(a,b))%3
        for c in A:
            assert R(a,add(b,c)) == (R(a,b)+R(a,c))%3
            assert R(add(a,b),c) == (R(a,c)+R(b,c))%3
print("9 charges, 8 anisotropic nonzero charges")
print("729 pairs of hexagon identities and 72 cell identifications")
print("PASS")
