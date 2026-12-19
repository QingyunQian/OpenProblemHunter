from math import sqrt,sin,cos,pi
def stiffness(theta,mu,s,E,H,A,Cm):
    n,c=abs(cos(theta)),sin(theta)
    if n==0 or c<=mu*n:raise ValueError
    return n*c*(c+s*mu*n)/(H/E+A*Cm)
def event(H,s,ratio=1.,A=1.,Cm=0.,mu=0.,theta=pi/4,E=100.):
    k=stiffness(theta,mu,s,E,H,A,Cm)
    n,c=abs(cos(theta)),sin(theta)
    sig=2.1/(n*(c+s*mu*n))
    a=.1/(k-1) if k>=1.1 else 1.1/k
    if abs(2.1-k*a-(2-min(1,a)))>1e-12:raise ArithmeticError
    def normal(u):return s*n*n*(sig-c*u/(H/E+A*Cm))
    D=a*(1+ratio*max(normal(a/2),0))/2
    val=sum(1+ratio*max(normal(a*(j+.5)/100),0) for j in range(100))*a/200
    if abs(val-D)>1e-10:raise ArithmeticError
    return k,a,D
for H in (20,50,100):
    cm,tm=[event(H,s) for s in (-1,1)]
    if [cm[2]>1,tm[2]>1]!=[H==100,H>=50]:raise ArithmeticError
    if event(H,1,0.)!=cm:raise ArithmeticError
    print("H stiffness slip compression tension",H,*cm,tm[2])
a=3.05-sqrt(3.05**2-4)
for s,k in [(-1,.55),(1,1+.1/a)]:
    H=25*sqrt(2)/k
    if abs(event(H,s)[2]-1)>1e-10:raise ArithmeticError
    print("sign, critical length",s,H)
if abs(event(20,1,A=2,Cm=.15)[0]-event(50,1)[0])>1e-12:raise ArithmeticError
