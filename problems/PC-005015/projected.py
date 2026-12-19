"""Construct projected oscillator spaces by orbit counts, without assuming factorization."""
from collections import Counter
from itertools import product
def partitions(n,j=1):
    if n==0:
        yield ()
        return
    for d in range(j,n+1):
        for p in partitions(n-d,d):
            yield (d,)+p
def test(D,T):
    for j in range(len(D)):
        assert T[j]==D[j]+2*sum((-1)**k*D[j-k*k] for k in range(1,j+1) if k*k<=j)
    # Forget 0..5. Recover each from indices >=6 and <=21 using J=4.
    recovered=[]
    for r in range(6):
        j=r+16
        assert j-9>=6 and j-25<0
        w=T[j]-D[j]-2*sum((-1)**k*D[j-k*k] for k in range(1,4))
        assert w%2==0
        recovered.append(w//2)
    assert D[:6]==recovered
    return recovered
if __name__=='__main__':
    basis=[[Counter(p) for p in partitions(n)] for n in range(22)]
    for sign in [1,-1]:
        D=[];T=[]
        for v in basis:
            d=t=0
            for i,p in enumerate(v):
                for j in range(i+(sign<0),len(v)):
                    # One symmetric/antisymmetric state per unordered orbit.
                    d+=1
                    t+=(-1)**sum(min(c,v[j][k]) for k,c in p.items())
            D.append(d);T.append(t)
        print('closed',sign,test(D,T))
    # Direct open occupation enumeration by DP on integer oscillator level,
    # worldsheet sign, and parity sign, including both residual number parities.
    L=43
    states=Counter({(0,1,1):1})
    for j in range(1,L+1):
        out=Counter()
        for (n,s,p),d in states.items():
            for k in range((L-n)//j+1):
                out[n+j*k,s*(-1)**(j*k),p*(-1)**(k//2)]+=d
        states=out
    for sign in [1,-1]:
        D=[];T=[]
        for n in range(int(sign<0),L+1,2):
            a,b=[states[n,sign,p] for p in [1,-1]]
            D.append(a+b);T.append(a-b)
        print('open',sign,test(D,T))
    print('direct projected bases PASS')
