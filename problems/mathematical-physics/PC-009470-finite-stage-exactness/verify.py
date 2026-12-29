"""PC-9470: finite-stage algebra checks, Python 3 standard library."""
from itertools import product
from fractions import Fraction as F

# The toy map (i,p) has p detecting the first coordinate.
# Its second coordinate dies at the next stage under a map that is zero
# only on cohomology. Exhaust all truncated vectors in F_2[T]/T^J.
def shift(x,n,J):
    return (x<<n) % (1<<J)

count=0
for J in range(5,9):
    for a,b in product(range(4),repeat=2):
        # D=0. p(x,y)=T^a x, i(x,y)=(x,y) modulo boundaries (0,T^b z).
        # ker p after extending to Laurent series has x=0.
        for x in range(1<<J):
            if shift(x,a,J):
                continue
            for y in range(1<<J):
                count += 1
                # Check the loss of a in precision and a denominator b.
                assert not x % (1<<(J-a))
                assert shift(x,b,J-a)==0
                assert shift(y,b,J-a)==shift(y%(1<<(J-a)),b,J-a)
                # This vector is the explicit primitive after clearing T^b.
                z=y%(1<<(J-a))
                assert (shift(x,b,J-a),shift(y,b,J-a))==(0,shift(z,b,J-a))
        # At full precision the unscaled truncated kernel implication can fail.
        if a:
            x=1<<(J-a)
            assert not shift(x,a,J) and x!=0
        if b:
            assert all(shift(z,b,J)!=1 for z in range(1<<J))
print('truncated kernel vectors',count)

# Rational rank tests for detecting all of H^2 in a finite sequence.
def rank(rows,n):
    rows=[list(map(F,row)) for row in rows]
    r=0
    for j in range(n):
        k=next((k for k in range(r,len(rows)) if rows[k][j]),None)
        if k is None:
            continue
        rows[k],rows[r]=rows[r],rows[k]
        d=rows[r][j]
        rows[r]=[a/d for a in rows[r]]
        for i in range(r+1,len(rows)):
            d=rows[i][j]
            rows[i]=[a-d*b for a,b in zip(rows[i],rows[r])]
        r+=1
    return r

total=0
for data in product(range(2),repeat=12):
    # V (3 coordinates) --d--> H^2 (2 coordinates) --r--> boundary.
    d=[data[0:3],data[3:6]]
    i=[data[6:9],data[9:12]]
    if rank(d,3)!=2 or rank(i+d,3)!=rank(i,3):
        continue
    for first,second in product(product(range(2),repeat=2),repeat=2):
        r=[first,second]
        p=[[sum(row[k]*d[k][j] for k in range(2)) for j in range(3)] for row in r]
        if rank(p+i,3)!=rank(p,3):
            continue
        total+=1
        assert rank(r,2)==2
print('rational diagrams',total)
assert total>0
