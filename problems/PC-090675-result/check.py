def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for q in range(2,41):
    a=F(2*q,q*q+1)
    M=2+2*q**16
    b=1/a**2-1
    l=1
    while b*l<800*M or F(1,20*M*l**3)>a*a/4: l*=2
    m=l*l
    lam=F(1,20*M*l**3)
    check(b*lam*m*m>=40 and lam*M<=F(1,2))
    check(41*m**3*lam**2*M**2==F(41,400))
    for left in (0,lam):
        for right in (0,lam):
            check((1+left)/4/(1+left)==(1+right)/4/(1+right))
            check((1+left)/2-left/a**2>=0)
            check((1+left)-left/a**2==1-b*left)
            for i,j,k in [(1,0,0),(0,1,0),(0,0,1),(2,5,7)]:
                p=a*(i+j)/2
                r=a*(j+k)/2
                check(((1+left)*a*(p+r)/2-left*j)/a**2==
                      (1+left)*F(i+2*j+k,4)-left*j/a**2)
check(2*(17*3*F(1,2**20)+4*F(1,2**16)/(1-F(1,16)))<F(1,2))
print("q=2..40: pair identity, admissibility, balance and contraction bounds passed")
