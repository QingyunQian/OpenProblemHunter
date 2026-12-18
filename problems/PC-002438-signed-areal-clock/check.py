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
