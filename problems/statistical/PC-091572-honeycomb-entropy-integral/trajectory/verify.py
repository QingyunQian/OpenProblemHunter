"""Honeycomb word coefficients and arithmetic substitution checks."""
from functools import lru_cache
from itertools import product
from math import comb,log

def word(l):
    def ok(ds):
        h=[0]
        for d in ds:
            h.append(h[-1]+(1 if d else -1))
            if h[-1]<0:return 0
        if h[-1]:return 0
        X=[(0,0)]
        for t in range(1,2*l+1):
            x=y=0
            for i in range(1,t+1):
                d=ds[i-1]
                if d and min(h[i:t+1])>=h[i]:
                    if d==3:x+=(-1)**(i-1)
                    else:y+=1 if d==1 else -1
            if any(h[i]<h[t] and min(h[i:t+1])>=h[i] and X[i]==(x,y) for i in range(t)):
                return 0
            X.append((x,y))
        return 1
    return sum(ok(ds) for ds in product(range(4),repeat=2*l))

@lru_cache(None)
def walk(P,k):
    if k==0:return 1
    x,y=P[-1]
    return sum(walk(P+(z,),i)*walk(P,k-1-i) for z in ((x,y-1),(x,y+1),(x+(-1)**(x+y),y))
               if z not in P for i in range(k))

ms=[walk(((0,0),),j) for j in range(16)]
assert ms[:5]==[word(j) for j in range(5)]
print('digit tests and first returns agree',ms[:5])
h=log(2)
print('j m_j A_j partial sum tail bound')
for j in range(1,16):
    a=sum((-1)**l*2**(j-l)*(comb(j+l,2*l)+comb(j+l-1,2*l))*ms[l] for l in range(j+1))
    assert abs(a)<=2**(j+1)
    h-=a/(j*2**(2*j+1))
    print(j,ms[j],a,"%.12f"%h,"%.4g"%(2**(-j)/(j+1)))
assert abs(h-.58170036638)<2**(-15)/16
def weight(n):
    v=comb(2*n,n)
    a=2**v
    z=a+1
    # Reduce the geometric series modulo z**a-1 before forming all its digits.
    b=sum(pow(z,i*v,z**a-1) for i in range(a))%(z**a-1)%z
    L=b+2
    Z=2**L
    return ((b**L-1)//(Z-1))%(Z-1)
for n in range(3):assert weight(n)==bin(n).count("1")
for n in range(30):
    q=2**(n+1)
    for k in range(n+3):
        assert (1+q)**n//q**k%q==comb(n,k)
        c=n*k+n+2
        assert 2**(c*k)%(2**c-n)==n**k
for T in (2,3,5):
    w=24
    Q=2**w
    vals=[(x,y,(x*x+2**y-5)**2) for x in range(T) for y in range(T)]
    Y=sum((Q-1)*(Q+1-P)*Q**(2*(x+T*y)) for x,y,P in vals)
    assert bin(Y).count("1")-w*T*T==w*sum(P==0 for x,y,P in vals)
print("small power, binomial and digit-weight tests OK")
