from math import asinh,pi,sqrt,cos,sin
M=1.
c=sqrt(6)*M
P=10.
def F(p,K,a=1.):
    x=c*p/(K*a)
    return K*a*(x*asinh(x)-x*x/(1+sqrt(1+x*x)))
def calc(K,n):
    h=2*P/n
    m=160
    b=[0j]*m
    var=var2=norm=0
    for i in range(n):
        p=(i+.5)*h-P
        x=c*p/K
        u=cos(pi*p/(2*P))/sqrt(P)
        du=-pi/(2*P)*sin(pi*p/(2*P))/sqrt(P)
        norm+=h*u*u
        var+=h*u*u*c*c*asinh(x)**2
        f=F(p,K)
        der=(F(p+1e-4,K)-F(p-1e-4,K))/2e-4
        var2+=h*(du*du+u*u*der*der)
        for j in range(m):
            z=(j+.5)*.5/m-.25
            arg=-p*z/sqrt(2)-f
            b[j]+=u*complex(cos(arg),sin(arg))*h/sqrt(2*pi)
    var+=pi*pi/(4*P*P)
    if abs(norm-1)>1e-10 or abs(var-var2)>1e-8: raise ArithmeticError
    return var,sum(abs(v)**2 for v in b)*.5/(sqrt(2)*m)
for K in [50,100,500]:
    # change variables t=1/a to integrate the phase
    v=sum((c*P)**2/(K+sqrt(K*K+(c*P*(i+.5)/5000)**2)) for i in range(5000))/5000
    if abs(v-F(P,K))>1e-7: raise ArithmeticError
    for a in [1,10,100]:
        if F(P,K,a)>(c*P)**2/(2*K*a): raise ArithmeticError
    x,y=calc(K,400)
    v,w=calc(K,800)
    if abs(y-w)>1e-5: raise ArithmeticError
    print("K",K,"variance %.8f P(abs(log ratio)<.25) %.8f"%(v,w))
