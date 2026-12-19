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

lam=.5
ratios=[]
for p in (.15,.25,.35):
    a=F(p)
    f=a*(1+lam*a)
    ratios.append((a/f)**2)
    if abs(ratios[-1]-(1+lam*a)**(-2))>1e-13:raise ArithmeticError
if not 0<ratios[2]<ratios[1]<ratios[0]<1:raise ArithmeticError
print("same entropies, changed propagation ratios",ratios)
