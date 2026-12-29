"""Exact rational root, barrier and cubic moment checks. Python 3."""
from fractions import Fraction as Q
from itertools import product
def root(c):
    lo,hi=Q(1),Q(2)
    for _ in range(100):
        mid=(lo+hi)/2
        if mid**3-mid<c: lo=mid
        else: hi=mid
    assert lo**3-lo<c<hi**3-hi and hi-lo<Q(1,10**29)
    return lo,hi
a,b=root(Q(2,9))
c,d=root(Q(1,3))
print('MUB, upper, max difference',float((4+2*c)/9),float((1+b)/3),float((1+b)/3-(4+2*c)/9))
assert Q(109,100)<a<b<Q(110,100)
assert a-Q(4,9)>Q(13,20)
for x in (0,2):
    # Endpoint minima of concave quadratic-minus-quartic barrier in x.
    gap=4*(x+2*a-Q(1,10))*((a+Q(2,3))/10-Q(1,100))-(1+(Q(x*x,4)+x*b+b*b)/10)**2
    print('endpoint positive margin',x,float(gap))
    assert gap>0
ceiling=((1+b)-(4+2*c)/3)*(3*b*b-1)*Q(20,13)
assert ceiling<Q(2091,100000)
print('necessary U for improvement <',float(ceiling))
# A rational test with nonprojective, noncommuting measurements.
I=((1,0,0),(0,1,0),(0,0,1))
def plus(*A): return tuple(tuple(sum(r) for r in zip(*row)) for row in zip(*A))
def mul(A,B):return tuple(tuple(sum(x*y for x,y in zip(r,s)) for s in zip(*B)) for r in A)
def scale(A,c):return tuple(tuple(c*x for x in r) for r in A)
def tr(A):return sum(A[j][j] for j in range(3))
def project(v):return scale(tuple(tuple(x*y for x in v) for y in v),Q(1,sum(t*t for t in v)))
def povm(v,w,c,d):
    A,B=scale(project(v),c),scale(project(w),d)
    return (A,B,plus(I,scale(A,-1),scale(B,-1)))
def h(A):return Q(tr(mul(A,A)),2)
def g(A):return Q(tr(mul(A,mul(A,A))),3)
def test(t):
    P=[povm(I[i],I[(i+1)%3],1,1) for i in range(3)]
    B=[povm((1,2,i),(i+3,-1,1),Q(1,3),Q(1,2)) for i in range(3)]
    Y=[]
    for p,b1 in zip(P,B):
        row=[]
        for A,B1 in zip(p,b1):
            C=plus(scale(A,1-t),scale(B1,t))
            row.append(plus(C,scale(I,-tr(C)/3)))
        Y.append(row)
    U=sum(Q(1,3)-h(A) for row in Y for A in row)/3
    d=e=barrier=d2=site=pair=Q(0)
    for X in product(*Y):
        A=plus(*X)
        v,z=h(A)-1,g(A)-Q(2,9)
        d+=v
        e+=z
        barrier+=v*(z-Q(2,3)*v)
        d2+=v*v
        site+=sum(Q(1,3)-h(H) for H in X)**2
        pair+=sum(tr(mul(X[i],X[j]))**2 for i,j in ((0,1),(0,2),(1,2)))
    assert d==-27*U and e<=-6*U and barrier>=-180*U
    assert d2==site+pair
for i in range(21):test(Q(i,20))
print('21 rational POVM checks, corrected barrier and pair cancellation passed')
