import math
from scipy.special import sici
from verify import coeff,F

def direct(beta,x):
    y=x/2 if beta<4 else x
    s=math.sin(y)/y
    ds=(math.cos(y)-s)/y
    if beta==2:return -s*s
    return -s*s+ds*(sici(y)[0]-(math.pi/2 if beta==1 else 0))

def series(beta,x):
    import cmath
    a=F(beta,2)
    amp={1:[1,4],2:[1,1],4:[1,math.pi/4,1/4]}[beta]
    result=0.
    for m,g in enumerate(amp):
        d=F(2*m*m)/a
        _,c=coeff(a,m,12-int(d))
        result+=2*g*(cmath.exp(1j*m*x)*sum(float(b)*(1j/x)**k for k,b in enumerate(c)
                                        if m+k)).real*x**(-float(d))
    return result

for beta in (1,2,4):
    for x in (64.25,105.3,205.7):
        err=abs(series(beta,x)-direct(beta,x))
        print(beta,x,'%.4g'%err)
        assert err<1.e-12
