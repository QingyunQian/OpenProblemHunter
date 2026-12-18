from math import cos,sin,pi,log,exp
for e in (.001,.01,.03):
    for N in (63,128):
        r=t=0.
        for i in range(N):
            x=2*pi*i/N;f=1+e*cos(x)
            d=-e*sin(x)/(2*f)
            dd=-e*cos(x)/(2*f)-2*d*d
            r+=(1+f)*(-4*dd-2*d*d)/f
            t-=(10/f+2)*d*d
        if t>=0 or abs((r-t)/N)>1e-13:raise ArithmeticError
        print(e,N,"trace at t=1",r/(2*N),t/(2*N))
for n in (3,19,55):
    f=x=1.
    for j in range(1,n+1):
        y=((n+1-j)/(n+1))**2; f*=exp(-log(x/y));x=y
    if abs(f-x)>1e-13:raise ArithmeticError
print("heat composition passed")
