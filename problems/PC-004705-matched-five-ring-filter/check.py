from fractions import Fraction as Q
from itertools import product

g = Q(1,10)
trials = list(product([Q(9,10),Q(11,10)],repeat=4))


def powers(z, h):
    t, u, v = g+h, g+h, 0
    for b,x,y in ((3,z[0],z[1]),(4,z[2],z[3])):
        t += h*x*x/(h*h+b*b*y*y)
        u += (x*x+y*y)*h/(2*(h*h+b*b))
        v += (x*x-y*y)*b/(2*(h*h+b*b))
    return (g/t)**2,g*g/(u*u+v*v)


def bounds(v):
    return (v*10**6).__floor__(),(v*10**6).__ceil__()


for h in (Q(0),Q(1,1000)):
    top, ctrl = zip(*(powers(z,h) for z in trials))
    if powers((1,1,1,1),h)[0] != powers((1,1,1,1),h)[1]:
        raise ArithmeticError("nominal mismatch")
    for data in (top,ctrl):
        print("loss",h,"mean and worst in millionths",bounds(sum(data)/16),bounds(min(data)),
              "yield",sum(p>=Q(95,100) for p in data),"/ 16")
    if min(top)<Q(95,100) or sum(top)-sum(ctrl)<16*Q(1,10):
        raise ArithmeticError("margin")
