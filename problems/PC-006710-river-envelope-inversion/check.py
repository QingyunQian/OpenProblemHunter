from math import isclose
for n in (.5,1.5,2,3):
    p=n/(n-1)
    for q in (.4,.8,2):
        a=1.3;x=n*a*q**(n-1)
        z=q**n*a+(n-1)*n**(-p)*x**p*a**(1-p)
        if not isclose(z,x*q):raise ArithmeticError
for i in range(1,81):
    x=i/10
    best=min(2*x,x+3)
    a=x/4 if x<=3 else x/2
    for j in range(1,401):
        u=j/100
        f=min(4*u,u+3)
        if f+x*x/(4*u)<best-1e-11:raise ArithmeticError
    if .75<a<1.5 or abs(min(4*a,a+3)+x*x/(4*a)-best)>1e-11:raise ArithmeticError
print("convex and concave characteristics, shock and missing ages verified")
