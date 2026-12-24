def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from math import exp
for p in [.05,.25,.91]:
    for lag in [.1,.7,1.5]:
        a=exp(-2*lag);s=.5+a*(p-.5)
        check(a*a*p*(1-p)<s*(1-s))
count=0
for steps in product([-1,0,1],repeat=9):
    u=[0]
    for b in steps:u.append(u[-1]+b)
    if u[-1] or max(map(abs,u))>3:continue
    w=[0]+[max(-min(3,8-j),min(u[j],3,8-j)) for j in range(9)]
    check(w[-1]==0 and max(abs(i-j) for i,j in zip(w,w[1:]))<=1)
    check(max(abs(i-j) for i,j in zip(w,u))<=2)
    count+=1
print("feasible control polygons",count,"and 9 delayed entropy tests")
