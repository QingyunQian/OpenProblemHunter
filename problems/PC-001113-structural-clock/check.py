from math import exp
from itertools import product
def prob(path,steps):
    return .5*__import__('math').prod((1+a*b*exp(-2*s))/2 for a,b,s in zip(path,path[1:],steps))
steps=[.1,.5,1.]
for z in product([-1,1],repeat=4):
    if abs(prob(z,steps)-prob(z[::-1],steps[::-1]))>1e-14:raise ArithmeticError
for x,y in [(1.,.5),(.5,1.)]:
    p=lambda t:1/(1+exp(1/t))
    skew=(p(x)-p(y))*(1-exp(-1))
    if skew*(x-y)<=0:raise ArithmeticError
    print("oriented asymmetry",skew)

from math import exp
for p1 in (.2,.4,.6,.8):
    for p in (.25,.75):
        for lag in (.1,1.,2.):
            u=exp(-lag)
            p2=p+(p1-p)*u
            val=0.
            for i in (0,1):
                q=p+(i-p)*u
                for j in (0,1):
                    x,y=i-p1,j-p2
                    val+=(p1 if i else 1-p1)*(q if j else 1-q)*x*y*(x-y)
            if abs(val-2*(p2-p1)*u*p1*(1-p1))>1e-14:raise ArithmeticError
print("24 centered third-moment direction checks passed")
