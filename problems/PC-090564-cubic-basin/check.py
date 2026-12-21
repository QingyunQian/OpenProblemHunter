"""Exact arithmetic in F_5[t]/(t^2-2) and Q(sqrt(5))."""
from itertools import product
from collections import Counter
from fractions import Fraction as F
G=list(product(range(5),repeat=2))
def mul(x,y):
    a,b=x
    c,d=y
    return ((a*c+2*b*d)%5,(a*d+b*c)%5)
def tr(x):
    return (2*x[0])%5
pairs=Counter()
for w in G[1:]:
    A=B=0
    for x in G[1:]:
        y,=[y for y in G[1:] if mul(x,y)==w]
        i,j=tr(mul(w,x)),tr(mul(w,y))
        # 4 cos(2*pi*t/5) in Q(sqrt(5))
        (a,b),(c,d)=[[(4,0),(-1,1),(-1,-1),(-1,-1),(-1,1)][v] for v in (i,j)]
        A+=a*c+5*b*d
        B+=a*d+b*c
    pairs[(88+F(A,4),F(B,4))]+=1
for (a,b),m in sorted(pairs.items()):
    print('Radial weight',a,'+',b,'sqrt(5), multiplicity',m)
assert pairs=={(64,0):6,(104,0):12,(114,0):6}
for sign in [1,-1]:
    def plus(x,y):
        return tuple((a+sign*b)%5 for a,b in zip(x,y))
    hist=Counter((plus(a,h),mul(a,h)) for a,h in product(G,repeat=2))
    assert max(hist.values())==2
r=F(9,100)
assert F(71,10)**2>50
lower=8*(1-2*r*r)-(20+F(142,10))*r-100*r*r-25*r**3
assert lower>0
gap=lower**2-2*(2+5*r)**2-r*r*(2+5*r)**4
assert gap>3
print('Exact gap lower coefficient',gap)
def cos4(i):
    return [(4,0),(-1,1),(-1,-1),(-1,-1),(-1,1)][i%5]
blocks=Counter()
for w in G[1:]:
    aa=bb=xx=yy=0
    for x,y in product(G[1:],repeat=2):
        if mul(x,y)!=w:
            continue
        i,j=tr(mul(w,x)),tr(mul(w,y))
        a,b=cos4(i)
        c,d=cos4(j)
        aa+=a*c+5*b*d
        bb+=a*d+b*c
        xx+=cos4(i-j)[0]-cos4(i+j)[0]
        yy+=cos4(i-j)[1]-cos4(i+j)[1]
    blocks[(88+F(aa,4),F(bb,4),F(xx,2),F(yy,2))]+=1
for b,m in sorted(blocks.items()):
    print('block',*b,'multiplicity',m)
assert sum(blocks.values())==24
for a,b,x,y in blocks:
    assert b==x==0 and a>=64 and (a-64)*(a+16-64)>=5*y*y
print('Corrected mixed block test, all eigenvalues at least 64')
