"""Checks for PC-2697. Only the Python standard library is needed."""
from math import sin,cos,factorial,sqrt,pi
from itertools import product,combinations
from fractions import Fraction as Q
from collections import defaultdict

def bitflip(x,i):
    return x^(1<<i)

def sign(x,i):
    return 1-2*((x>>i)&1)

def encoded(n,angles,K):
    # All logical X rotations below are real rotations about the y axis.
    t=[cos(a/2) for a in angles]
    v=[sin(a/2) for a in angles]
    y=[0.]*(1<<n)
    for mask in range(1<<n):
        amp=1.0
        for j in range(n):
            amp*=v[j] if (mask>>j)&1 else t[j]
        x=mask
        if not K:
            for j in range(1,n):
                if (x>>j)&1:x=bitflip(x,0)
        else:
            # Apply CZ gates first, then the fanout from site zero.
            if x&1:
                for j in range(K,n):
                    amp*=sign(x,j)
                for j in range(2,K):
                    x=bitflip(x,j)
        y[x]=amp
    if K:
        return sum(r*y[i^3] for i,r in enumerate(y))
    return sum(-r*r*sign(i,0)*(1+sum(sign(i,j) for j in range(1,n))/n) for i,r in enumerate(y))

def formula(angles,K):
    import math
    if K:
        return math.prod((sin(a)if j<K else cos(a))for j,a in enumerate(angles))
    p=[cos(a)for a in angles]
    return -math.prod(p)-sum(math.prod(p[:j]+p[j+1:]) for j in range(1,len(p)))/len(p)

def test_energy():
    worst=0.
    for n in range(2,9):
        for K in [0,*range(2,n+1)]:
            for a in range(4):
                angles=[0.39*(1+a)*(j+1)-0.7 for j in range(n)]
                worst=max(worst,abs(encoded(n,angles,K)-formula(angles,K)))
    assert worst<1e-12
    print('statevector energy formula, max error',worst)

def moment(exp,w):
    if any(v%2 for v in exp):return Q()
    y=Q(1)
    for a in exp:y*=w**a/(a+1)
    return y
def indices(k,m):
    if m==1:
        yield (k,)
    else:
        for j in range(k+1):
            for v in indices(k-j,m-1):yield (j,)+v
def gradient(k,m,K,coord):
    terms=[]
    for e in indices(k,m):
        coeff=Q(1)
        for j,a in enumerate(e):
            order=a+(j==coord)
            if order%2!=(j<K):coeff=0;break
            coeff*=Q((-1)**(order//2),factorial(a))
        if coeff:terms.append((e,coeff))
    return terms
def variance(terms,w):
    s=sum(y*moment(a,w) for a,y in terms)
    q=sum(y*z*moment(tuple(i+j for i,j in zip(a,b)),w)for a,y in terms for b,z in terms)
    return q-s*s
def jet_test():
    m=4
    w=Q(1,4)
    R2=m*w*w
    for K in (2,3,4):
        for coord in (0,3):
            terms=[]
            for k in range(9):
                g=gradient(k,m,K,coord)
                assert variance(g,w)<=(2*R2)**k/factorial(k)
                terms.extend(g)
                if k<K-1:assert variance(terms,w)==0
            a=(1-sin(2*float(w))/(2*float(w)))/2
            v=(a**(K-1)*(1-a)**(m-K+1) if coord<K else a**(K+1)*(1-a)**(m-K-1))
            diff=abs(sqrt(float(variance(terms,w)))-sqrt(v))
            first=sqrt(float((2*R2)**9/factorial(9)))
            assert diff<=first/(1-sqrt(float(2*R2/10)))
            print('sine factors, coordinate, degree-8 SD error',K,coord,'%.4g'%diff)
    print("rational variance and homogeneous-tail checks passed")

if __name__=='__main__':
    assert __debug__
    test_energy()
    jet_test()
