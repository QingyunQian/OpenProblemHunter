import numpy as np
from itertools import product
assert max(a*b+a*d+c*b-c*d-a-b for a,c,b,d in product([0,1],repeat=4))==0
v,r,A,B,p=.95,.25,.87,.9,.08
a=v*r/(1+r*r+2*v*r)
u=np.array([0.,1.])
x=np.sqrt([a,1-a])
y=x*[-1,1]
R=np.array([[1,v*r],[v*r,r*r]])/(1+r*r)
def P(i,j):
    z=i*j
    return A*B*z@R@z
J=P(u,u)+P(u,y)+P(x,u)-P(x,y)-(A+B)*R[1,1]
assert abs(J-A*B*R[1,1]*(2+v*v/(1+r*r+2*v*r)-1/A-1/B))<1e-14 and J>0
print(a,J,p*J/4)
