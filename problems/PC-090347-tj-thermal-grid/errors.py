"""Rational arithmetic budgets for the new blocks. Run with assertions enabled."""
from fractions import Fraction as F
from math import comb
u = F(1,2**53)
def g(n): return n*u/(1-n*u)
def C(n,j): return comb(n,j) if 0<=j<=n else 0
def sqE(n,j):
    b=2*(n-2)
    pairs=(n-5)*6+12
    t=2*b*C(n-3,j-1)
    t2=t+2*(pairs*(C(n-4,j-1)+C(n-4,j-2))+(comb(b,2)-pairs)*4*C(n-5,j-2))
    return F((n-2)**2*C(n-1,j)-(2*(n-2)-1)*t+t2,4)

def estimates():
    for n in (18,20):
        for j in range(n//2):
            top=(n==20)
            d=C(n-1,j)-top*C(n-1,j-1)
            e=sqE(n,j)-top*sqE(n,j-1)
            assert e>=0
            if n==20:
                assert d<=(2907 if j<5 else 25194)
                assert e<=(25323 if j<5 else 187434)
            else:
                assert e<=(34489 if j<=5 else 150007)
    # u, norm and assembly bounds described in the argument.
    def proj(s,h,k):
        du=s*g(180)
        db=50*du+g(350)*60*(s+du)
        return F(142,100)*(du*31+(1+du)*db+g(k)*(s+du)*(h+db))+g(6)*(h+1)
    def raw(s): return F(142,100)*s*110*g(350)+g(6)*1300
    for kind,dim,s,h,construction,q,limit in [
        ('P20', 9999,101,1230,raw(101),8*(96+105)+32, 30),
        ('S20', 2907,55,378,proj(55,377,2970),2912, 30),
        ('L20',25194,160,1076,proj(160,1075,440),457, 30),
        ('R18s',3200,57,420,raw(57),3206, 15),
        ('R18l',12600,113,845,raw(113),457, 15)]:
        p=g(q)
        tau=F(12,10**10)
        gram=(tau+p*dim)/(1-s*p)
        assert gram<F(1,10**7) and dim+s*gram<s*s
        resid=(tau+p*s*h+g(8)*(2+p)*s*h+2*h*g(500))/(1-g(8)-g(500))
        e=construction+resid/(1-gram)
        print(kind, 'input error %.5g, Gram %.5g, eigenvalue error %.5g' % (construction,gram,e))
        assert e< F(limit,10**9)
        eps=F(16 if limit==30 else 8,10**8)
        assert (1+F(1,10**10))/(1-5*e)<1+eps
        assert (1-F(1,10**10))*(1-5*e)>1-eps
if __name__=='__main__': estimates()

