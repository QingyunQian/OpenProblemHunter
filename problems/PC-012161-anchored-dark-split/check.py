from math import tanh,exp
for t in [-2,-1,0,1,2]:
    for s in [-1,1]:
        z=tanh(t/2)
        f=.96+s*.02*z
        df=s*.01*(1-z*z)
        if s*df<=0 or (t==0 and f!=.96): raise ArithmeticError
        for l in [.1,.3,.6]:
            D=exp(-l*t)
            c=f*D
            x=2+(1-f)*D
            dc=df*D-l*c
            dx=-df*D-l*(1-f)*D
            if max(abs(dc+l*c-D*df),abs(dx+l*(x-2)+D*df),abs(x+c-2-D),abs(c/(f*exp(-.3*t))-D/exp(-.3*t)))>1e-13: raise ArithmeticError
    print(t,"opposite signs, equal total and contrast")
