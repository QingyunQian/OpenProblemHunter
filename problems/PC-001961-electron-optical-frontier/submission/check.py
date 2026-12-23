import numpy as np
from math import factorial
s,g,L=.45,2.1,9
a=np.arange(-4,5)*2*np.sqrt(np.pi)
c=np.exp(-s*s*a*a/2)
c/=np.sqrt(c@np.exp(-np.subtract.outer(a,a)**2/(4*s*s))@c)
w=np.sqrt(2*s/(1+s*s))*np.exp(-a*a/(2*(1+s*s)))
r=np.sqrt(2)*a/(1+s*s)
t=(s*s-1)/(1+s*s)
V=[w,r*w]
for j in range(1,L-1):V.append((r*V[-1]+np.sqrt(j)*t*V[-2])/np.sqrt(j+1))
h=np.array(V)@c
p=np.array([np.exp(-g*g)*g**(2*j)/factorial(j) for j in range(L)])
for name,x in [('grid',h),('cat',np.sqrt(p)*(np.arange(L)%2==0)/np.sqrt((1+np.exp(-2*g*g))/2))]:
    inp=x/np.sqrt(p)
    inp/=np.linalg.norm(inp)
    y=np.sqrt(p)*inp
    success=y@y
    F=(x@y)**2/success
    print(name,F,success,inp)
    if name=='grid':assert F>.994 and success>.017
