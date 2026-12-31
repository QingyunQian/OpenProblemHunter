"""Finite checks for the two single-shell Navier-Stokes laws."""
from math import sin,cos,cosh,sinh,sqrt,exp,fsum,pi
for N in (8,32,128,512):
    M=8*N
    v=N**-3
    r=[0.]*(M+2)
    for n in range(M,0,-1):r[n]=1/(r[n+1]+2*v*(1+n*n))
    b=[1/(v+r[1])]
    for n in range(1,M+2):b.append(r[n]*b[-1])
    power=v*(b[0]**2+2*fsum((1+n*n)*b[n]**2 for n in range(1,M+1)))
    assert abs(power-b[0])<1e-10
    E=b[0]**2+2*fsum(x*x for x in b[1:])
    print("A N, b0, norm squared/N",N,"%.10g"%b[0],"%.8g"%(E/N))
for h in (.1,.25,.8):
    for y in (0,.7,pi):
        w=1+2*fsum(exp(-n*h)*cos(n*y) for n in range(1,500))
        assert abs(w-sinh(h)/(cosh(h)-cos(y)))<1e-10
print('Poisson kernel check OK')
def ker(x):
    if x<.15:
        x2=x*x
        return x2*(1/30+x2*(-1/840+x2/45360)),x2*(1/15+x2*(-1/210+x2/7560))
    k=(sin(x)-x*cos(x))/x**3
    return 1/3-k,3*k-sin(x)/x
print("model spectral weights n^(-1-alpha), 200000 terms plus constant kernel tail")
for a in (.5,2/3):
    M=200000
    for r in (.1,.02,.004):
        s=(M+.5)**(-a)/(3*a)
        d=0
        for n in range(1,M+1):
            k,l=ker(r*sqrt(n*n+1))
            s+=n**(-1-a)*k
            d+=n**(-1-a)*l
        print("alpha %.8g r %.4f scaled %.8f log slope %.8f"%(a,r,s/r**a,d/s))
    assert abs(d/s-a)<.002
