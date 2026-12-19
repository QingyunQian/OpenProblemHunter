from math import log
def basis(x):
    # Reduction-of-order integral via y=1/t
    a=x*x-1
    n=4096
    j=sum(((i+.5)/(n*x))**4/(1-((i+.5)/(n*x))**2)**3 for i in range(n))/(n*x)
    return a,-15*a*j
for x,y,z in ((4,6,7),(8,11,12)):
    a,b=basis(x);c,d=basis(y);g,h=basis(z)
    det=a*d-b*c
    if not det>0:raise ArithmeticError
    u,v=3*a-7*b,3*c-7*d
    e=(u*d-v*b)/det;q=(a*v-c*u)/det
    if abs(e-3)+abs(q+7)>1e-7:raise ArithmeticError
    print("determinant, E, Q, third-shell residual",det,e,q,g*(e-3)+h*(q+7))

from math import pi,cos
def nodes(n):
    for i in range(n):
        x=cos(pi*(i+.75)/(n+.5))
        for _ in range(12):
            a,b=1.,x
            for j in range(2,n+1):
                a,b=b,((2*j-1)*x*b-(j-1)*a)/j
            d=n*(a-x*b)/(1-x*x)
            x-=b/d
        yield x,2/((1-x*x)*d*d)
def curvature(r,m,fluid,n):
    R,M,D=1.,1e-6,7.
    num=den=0.
    for x,w in nodes(n):
        u=-3*m*(r*D)**2/(D*D+r*r-2*r*D*x)**2.5
        a,b,c,d,e,f=1.,x,0.,1.,0.,0.
        for l in range(2,19):
            a,b,c,d,e,f=b,((2*l-1)*x*b-(l-1)*a)/l,d,((2*l-1)*(b+x*d)-(l-1)*c)/l,f,((2*l-1)*(2*d+x*f)-(l-1)*e)/l
            gs=M/R**2
            zeta=(m*R**l/D**(l+1))/(gs-3*gs/(2*l+1))
            if fluid: u-=3*gs*zeta*(R/r)**(l+1)*f/(2*l+1)
        t=(1-x*x)*u/r**2
        z=3*(1-x*x)
        num+=w*t*z
        den+=w*z*z
    return 2*r*r*num/den
def fit(r,y):
    a,b,c=[z*z for z in r]
    d,e,f=[-3/z**3 for z in r]
    u,v,w=y
    E=(u*e-v*d)/(a*e-b*d)
    Q=(a*v-b*u)/(a*e-b*d)
    return -Q/E,abs(w-c*E-f*Q)/abs(w),E
for r in [(1.2,1.6,2.),(1.5,2.3,2.7),(1.2,2.7,1.6)]:
    for m in [1e-7,1e-9]:
        for fluid in (False,True):
            for n in (24,48):
                lam,res,E=fit(r,[curvature(x,m,fluid,n) for x in r])
                if max(abs(lam-.5*fluid),res,abs(E/(-2*m/343)-1))>1e-9:raise ArithmeticError
            print(r,m,fluid,"lambda %.10g residual %.3g"%(lam,res))
    print("nonresponsive + r^4",r,"lambda %.8g residual %.6g"%fit(r,[x*x+.001*x**4 for x in r])[:2])
