def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,pi,sqrt
def moment(b,p,r,J=21):
    Z=sum(2**(-b*j) for j in range(1,J+1))
    y=0
    for j in range(1,J+1):
        q=2**(-b*j)/Z
        d=.01*2**(-8*j/3)/q
        a=sqrt(d/(1-d/2))
        check(a<1 and abs(a*a/(1+a*a/2)*q-.01*2**(-8*j/3))<1e-14)
        v=lambda t:-a*2**j*sin(t)/(1+a*a*cos(t)**2)
        y+=q*sum(abs(v(t+2**(j-r))-v(t))**p for t in [2*pi*l/128 for l in range(128)])/128
    return y
for b in (1/3,2/3):
    for p in (2,4):
        z=b+p*(1/3-b/2)
        x=[moment(b,p,r)*2**(z*r) for r in range(5,14)]
        check(0<min(x) and max(x)<2*min(x))
        print("b %.4f p %d exponent %.4f scaled spread %.5f"%(b,p,z,max(x)/min(x)))
