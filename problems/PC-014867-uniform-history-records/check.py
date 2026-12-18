from fractions import Fraction as F
from itertools import product
def check(b):
    if not b: raise ArithmeticError()
for n in range(2,13):
    # coefficients after coherent recording in units 1/(n sqrt(n))
    b=[[1]*n for i in range(n)]+[[n*int(i==j)-1 for j in range(n)] for i in range(n)]
    check(sum(sum(z*z for z in v) for v in b)==n**3)
    error=sum(sum(z*z for j,z in enumerate(v) if j!=i%n) for i,v in enumerate(b))
    check(F(error,n**3)==F(2*(n-1),n*n))
    check(sum(sum(x)**2 for x in zip(*b[:n]))==n**3)
    for i,j in product(range(n),repeat=2):
        if i!=j: check(sum(x*y for x,y in zip(b[n+i],b[n+j]))==-n)
    if n<7:
        # e_i after subtracting the projected final state for the coordinate/flag decoder
        e=[[-x for x in v] for v in b[n:]]+b[n:]
        lhs=sum(sum(z*z for z in v) for v in e)
        signs=0
        for s in product((-1,1),repeat=2*n):
            signs+=sum(sum(a*z for a,z in zip(s[off:off+n],col))**2
                        for off in (0,n) for col in zip(*e[off:off+n]))
        check(signs==lhs*4**n)
print('n=2..12: exact recording and interference example. n=2..6: all signs checked')
