from fractions import Fraction as F
for d in (1,2,3):
    m=2**d
    def R(c,n):
        q=n+n*(n-1)*c
        return n*n*c/q,q
    for t in (F(0), F(1,32), F(1,3), F(2)):
        c=t/(1+t)
        x,q=R(c,m)
        y,r=R(x,m)
        if (y,q*r)!=R(c,m*m) or x!=m*t/(1+m*t):
            raise ArithmeticError
    for same in (0,1):
        aq=m*(m-1)
        ah=m*m-m*same
        if F(ah,m)-F(aq,m)*same!=m*(1-same):
            raise ArithmeticError
    print(d,"white-noise expansion",m)
