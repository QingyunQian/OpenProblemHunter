from math import exp,log
for b in (-1.,1.):
    v=-b/(1+exp(2-b))
    def values(t):
        p=1/(1+exp(2/t-b))
        a=-p*log(p)-(1-p)*log(1-p)
        x=a+v+b*p
        d=p*(1-p)*(2/t)**2
        m=p*(1-p)*2*b/t
        return a/x,((1-a/x)*d-m)/x,1/(a*t),1/(x*t)
    y=[];u=[]
    for j in range(41):
        t=.85+.01*j
        r,g,i,k=values(t)
        if abs(g-(values(t*exp(1e-6))[0]-values(t*exp(-1e-6))[0])/2e-6)>1e-7:raise ArithmeticError
        y.append(i);u.append(k)
    d=max(abs(i*l-j*k)/(k+l) for i,k in zip(y,u) for j,l in zip(y,u))
    z=max((i-d)/k for i,k in zip(y,u))
    if abs(max(abs(i-z*k) for i,k in zip(y,u))-d)>1e-10:raise ArithmeticError
    print(b,"anchor ratio, slope",values(1)[:2],"minimax error C/log(10)=1",d)
