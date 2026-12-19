from math import sqrt
def advance(q,p,n):
    h=-2/n
    for k in range(n):
        b=sqrt((1+(k+.5)*h)**2+.05**2)
        p-=h*b*4*q/2
        q+=h*p/b
        p-=h*b*4*q/2
    return q,p
old=None
for n in (2000,4000,8000):
    a,b=advance(1,0,n)
    c,d=advance(0,1,n)
    if abs(a*d-b*c-1)>1e-10:raise ArithmeticError
    if old and abs(old-a)>1e-4:raise ArithmeticError
    old=a
    print(n,round(a,9),round(a*d-b*c,10))

from math import log,exp,erfc,sqrt
# Scalar Gaussian word L=-Z^2 for standard normal Z, C=1.
for m in range(1,25):
    moment=1
    for j in range(1,4*m,2):moment*=j
    if moment>(4*m)**(2*m):raise ArithmeticError
for u in (.1,7.9,8,17,42,100,300):
    if erfc(sqrt(u/2))>4**(-int(u/8)) or 4**(-int(u/8))>4*exp(-log(4)*u/8):
        raise ArithmeticError
print("24 Gaussian moments and seven scalar tail comparisons verified")
