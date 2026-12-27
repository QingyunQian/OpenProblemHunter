"""Exact checks of the 18 x 10 one-PR inequality, Python 3.8+, standard library."""
from itertools import product
from fractions import Fraction as F
from math import isqrt

N=9
types=range(6)
pairs=list(product(types,repeat=2))

def value(word, coeff):
    # Types 0..5 are (+det, -det, +PR_0, -PR_0, +PR_1, -PR_1).
    # The column contains an Alice marginal of +1.
    f=[1,0,0]
    for x,u in zip(word,coeff):
        f[x//2]+=u*(-1 if x%2 else 1)
    return max(abs(f[0]), abs(f[1]+f[2]), abs(f[1]-f[2]))

def mean(x):
    return (1,-1,0,0,0,0)[x]

def cost(i,j,k,z):
    return (-mean(j)
            +value((i,j,k,z),(-1,0,-1,1))
            +value((i,j,k,z),(1,-1,1,0)))

def optimum(z):
    # Exact maximum among all closed walks of length N in the pair graph.
    table={(i,j,k):cost(i,j,k,z) for i,j,k in product(types,repeat=3)}
    best=-1000
    for start in pairs:
        layer={start:0}
        for _ in range(N):
            nxt={}
            for (i,j),v in layer.items():
                for k in types:
                    nxt[j,k]=max(nxt.get((j,k),-1000),v+table[i,j,k])
            layer=nxt
        best=max(best,layer[start])
    return best+5*mean(z)

def rootlo(x):
    m=10**10
    return F(isqrt(x.numerator*m*m//x.denominator),m)

def verify():
    scores=[optimum(z) for z in types]
    print("maxima for fixed pole types",scores)
    assert max(scores)==50
    k=F(187938,100000)
    assert 1<k<2 and k**3-3*k<1
    a=F(4,5)
    def B(y):
        return a*(2-y)*(2-a*y)
    def A(y):
        return 4-(1+2*a)*y
    eps=F(1,10**10)
    worst=F(1)
    n=16384
    end=F(277,500)
    for i in range(n):
        l,r=end*i/n,end*(i+1)/n
        assert B(r)>0 and A(r)>0
        num=k*k*l*B(r)
        den=A(l)+rootlo(A(l)**2+k*k*r*r*B(l))+eps
        low=-2-3*a-F(5,9)+a*l+num/den+rootlo((1-a)**2+(1+k)**2*B(r))
        worst=min(worst,low)
    print("intervals",n,"scaled margin floor (millionths)",worst*10**6//1)
    assert worst>0
    print("PASS")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    verify()
