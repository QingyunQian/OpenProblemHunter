def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,exp
z=sum(1/k**3 for k in range(1,20000))
def radial(n):
    return sum(((j+.5)/n)**2/(exp((j+.5)/n)+1) for j in range(40*n))/n
r=.5
v=radial(2048)*r*((1-r)**-2-(1+r)**-2)/(4*pi)
check(abs(v-2*z/(3*pi))<1e-8)
print('thermal coefficient %.8f'%v)
for k in (1,3,5,7):
    a=.5**k
    for j in range(1,k+1):a/=j
    b=a
    for j in range(1,12):
        a*=-.25/(j*(k+j))
        b+=a
    print(k,'leading peak current %.9g'%(-2*b*.45826713))
