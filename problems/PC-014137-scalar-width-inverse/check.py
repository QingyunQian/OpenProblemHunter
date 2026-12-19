from math import pi,sqrt,sin,cos
m=20000
for e in [.1,.5,1]:
    # v=e sin^2(t), branch derivatives include the common shear
    P=0
    for i in range(m):
        t=pi*(i+.5)/(2*m)
        u=sqrt(e)*sin(t)
        dp=.2+1/(2*u)
        dm=.2-1/(2*u)
        P+=sqrt(2)*(dp-dm)*2*u*pi/(2*m)
    w=2*sqrt(e)*P/(pi*sqrt(2))
    if abs(w-2*sqrt(e))>1e-10: raise ArithmeticError
    print("energy %.2f period %.8f width %.8f"%(e,P,w))
for n in [2,4,6,10]:
    if abs(3/(.5+1/n)-6*n/(n+2))>1e-13: raise ArithmeticError
    print(n,6*n/(n+2))

for eps in (-.32,0,.2):
    for e in (.1,.5,1):
        X=0.
        center=0.
        for i in range(m):
            t=pi*(i+.5)/(2*m)
            u=sqrt(e)*sin(t)
            X+=sqrt(2)*2*u*((u+eps*u*u)*(.5/u+eps)-(-u+eps*u*u)*(-.5/u+eps))*pi/(2*m)
            center+=1.5*eps*e*(1-((i+.5)/m)**2)/m
        if max(abs(X/(pi*sqrt(2))-1.5*eps*e),abs(center-eps*e))>1e-9: raise ArithmeticError
        print("shear %.3f energy %.2f mean %.7f center %.7f"%(eps,e,X/(pi*sqrt(2)),center))
