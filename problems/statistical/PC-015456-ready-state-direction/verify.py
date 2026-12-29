"""Aggregate the exact microcanonical probabilities by overlap, with no sampling."""
from math import comb
from fractions import Fraction as Q
def shell(m,k,a):
    for j in range(max(0,k+a-m),min(k,a)+1):
        yield k+a-2*j,Q(comb(a,j)*comb(m-a,k-j),comb(m,k))
for m in (16,32,64,128):
    h=m//4
    d=m//16
    N=2*comb(m,h)
    W=sum(comb(m,j) for j in range(d+1))
    q=Q()
    norm=Q()
    for j in range(d+1):
        for k in (h,m-h):
            for x,p in shell(m,k,j):
                assert (x>m//2)==(k>m//2)
                marg=p*Q(comb(m,j),2*W)
                norm+=marg
                a=Q()
                for l in (h,m-h):
                    for y,v in shell(m,l,x):
                        if y<=d:
                            assert (l>m//2)==(x>m//2)
                            a+=v/2
                assert 1<=N*a<=W
                q+=marg*a
    assert norm==1
    print('cells',m,'future ready',q,'upper',Q(W,N))
