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
