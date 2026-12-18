from math import cos,sin
m=2
for R in (4,10,100,1000):
    w=1/R
    x=1/R**2
    q=(cos(R),sin(R),x)
    a=m*x*x
    b2=m*4*x*x
    observed=m*(q[0]**2+q[1]**2)
    lower=m-a-b2/w**2
    if not 0<lower<=observed+1e-12:raise ArithmeticError
    print(R,lower)
