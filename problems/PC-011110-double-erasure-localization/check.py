"""Integer Gram checks for a Bell measurement by two local Bell analyzers."""
from itertools import product
from fractions import Fraction as Q


def transpose(a):
    return list(map(list, zip(*a)))


def block_product(a, i, j):
    return [[sum(u*v for u,v in zip(r[i::2],s[j::2])) for s in a] for r in a]


def bell(x,i,j):
    return int((i^j)==x//2)*(-1)**(i*(x%2))


# W is multiplied by sqrt(8). Local index runs fastest.
pairs = list(product(range(4), range(2)))
w = [[sum(bell(x,i,k)*bell(y,j,k) for k in (0,1)) for y,j in pairs] for x,i in pairs]
for m in (w,transpose(w)):
    for i,j in product(range(2),repeat=2):
        block=block_product(m,i,j)
        ref=block_product(m,0,0)
        if block != (ref if i==j else [[0]*8 for _ in range(8)]):
            raise ArithmeticError("erasure failed")
for c,i,j,k,l in product(range(4),range(2),range(2),range(2),range(2)):
    s=sum(w[2*x+i][2*y+j]*w[2*x+k][2*y+l] for x,y in product(range(4),repeat=2) if (x^y)==c)
    if s!=4*bell(c,i,j)*bell(c,k,l):
        raise ArithmeticError("coarse graining failed")
print("both erasure identities and all 64 Bell effect entries verified")
for d in range(2,8):
    for n in (1,5,20,100):
        f=Q(n,n+d*d-1)
        if (d*d*f-1)/(d*d-1)!=Q(n-1,n+d*d-1):
            raise ArithmeticError
print("port visibility conversion checked")
