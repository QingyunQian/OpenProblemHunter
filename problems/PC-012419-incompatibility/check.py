"""Rational checks of the qubit inequalities and a small algebraic extraction."""
from fractions import Fraction as Q
from itertools import product


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def vecsum(rows):
    return tuple(map(sum,zip(*rows)))


def prod(xs):
    r=Q(1)
    for x in xs:
        r*=x
    return r


def check(frames):
    k=len(frames)
    for frame in frames:
        assert sum(p for p,v in frame)==1
        assert all(dot(v,v)==1 for p,v in frame)
        assert vecsum([tuple(p*x for x in v) for p,v in frame])==(0,0,0)
    rows=[]
    for labels in product(*(range(len(f)) for f in frames)):
        draws=[frame[i] for frame,i in zip(frames,labels)]
        law=prod(p for p,v in draws)
        vectors=[v for p,v in draws]
        S=vecsum(vectors)
        rows.append((labels,law,dot(S,S),vectors))
    low=2*(Q(k*k,3)-k)
    for index in range(-1,k):
        shifted=[(p*(1 if index<0 else 1+lab[index]),s,V) for lab,p,s,V in rows]
        total=sum(r[0] for r in shifted)
        assert sum(p*s for p,s,V in shifted)==k*total
        variance=sum(p*(s-k)**2 for p,s,V in shifted)/total
        pair=4*sum(p*dot(V[i],V[j])**2 for p,s,V in shifted
                   for i in range(k) for j in range(i))/total
        assert variance==pair and variance>=low
    print("k",k,"tuples",len(rows),"single-label tilts verified")


def axis(i):
    return [(Q(1,2),tuple(s*int(i==j) for j in range(3))) for s in (-1,1)]


def triangle(i):
    # A nonuniform three-outcome rank-one POVM in a coordinate plane.
    f=[(Q(1,3),(1,0,0)),(Q(1,4),(0,1,0)),(Q(5,12),(-Q(4,5),-Q(3,5),0))]
    return [(p,v[i:]+v[:i]) for p,v in f]


def root_test():
    # One equation x^2=1 and objective x^2. The critical equation of
    # (x^2-1)^2+t*x^2+t^2*x^6 gives a five-dimensional quotient.
    for t in (Q(1,2),Q(1,5),Q(1,100)):
        a=(4-2*t)/(6*t*t)
        b=-4/(6*t*t)
        def X(v):
            return [0,v[0]+a*v[4],v[1],v[2]+b*v[4],v[3]]
        for i in range(5):
            v=[Q(i==j) for j in range(5)]
            y=X(v)
            z=X(X(y))
            assert X(X(z))==[a*s+b*r for s,r in zip(y,z)]
    print("quintic multiplication identity passed")


for k in (2,3):
    check([axis(i) for i in range(k)])
check([triangle(0),triangle(1),triangle(2),axis(2)])
check([triangle(0),axis(1),triangle(1),axis(2),axis(0)])
assert 1/(2-(Q(16,3)-4)/(2*36))==Q(54,107)
root_test()
