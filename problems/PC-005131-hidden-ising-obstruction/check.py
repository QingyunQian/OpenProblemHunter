from math import log,atanh,exp
d=17e-6
x=8*d
bound=d+4*x*(1+x)/(1-x)**3+4*x/(1-x)**2+x/(1-x)
if bound>=.01:raise ArithmeticError
q=.9
z=q**80
logs={(a,b):log(1+a*q*z+b*q*z*z+a*b*q*q*z) for a in (-1,1) for b in (-1,1)}
strength=sum(abs(sum(y*a*b**j for (a,b),y in logs.items())/4) for j in (0,1))
if strength<=atanh(z):raise ArithmeticError
print("escape failure upper bound",bound,"strength ratio",strength/atanh(z))
def beta(q):
    dist={(1,1):.25,(1,-1):.5,(-1,1):.25,(-1,-1):0}
    z=sum(w*(a*q+a*b*q*q)/2*q for (a,b),w in dist.items())
    if abs(z-q*(q-q*q)/4)>1e-12: raise ArithmeticError
    return atanh(z)
if not beta(.9)<beta(.65)>beta(.2):raise ArithmeticError
for r in (.1,.4,.8):
    P=[1/(1+exp(-2)),1/(1+exp(2))]
    a=[r,1-r]
    b=a[::-1]
    X=sum(P[i]*a[i] for i in range(2))
    Y=sum(P[i]*b[i] for i in range(2))
    C=sum(2*(j-i)*P[i]*a[i]*b[j] for i in range(2) for j in range(2))
    if C<X*log(X/Y)-1e-14:raise ArithmeticError
print("partial flip Jensen sign verified")
