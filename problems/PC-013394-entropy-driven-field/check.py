from math import log2,comb,sin
def F(p):
    p=min(.45,max(.05,p))
    return -p*log2(p)-(1-p)*log2(1-p)
p=.25
last=100
for n in (16,64,256):
    avg=sum(comb(n,i)*p**i*(1-p)**(n-i)*F(i/n)**(-2) for i in range(n+1))
    err=abs(avg-F(p)**(-2))
    if not err<last:raise ArithmeticError
    last=err
    print("halves",n,"inverse square error",err)
for b in (.2,.1,.05):
    d=1-4*sin(b/2)**2/b**2
    if not 0<d<=b*b/12:raise ArithmeticError
    print(b,d)
