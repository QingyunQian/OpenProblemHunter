import numpy as np
from math import pi,factorial
for s in (.45,.55):
 N=48
 a=np.arange(-4,5)*2*np.sqrt(pi)
 c=np.exp(-s*s*a*a/2)
 M=np.exp(-np.subtract.outer(a,a)**2/(4*s*s))
 c/=np.sqrt(c@M@c)
 w=np.sqrt(2*s/(1+s*s))*np.exp(-a*a/(2*(1+s*s)))
 r=np.sqrt(2)*a/(1+s*s);t=(s*s-1)/(1+s*s)
 V=[w,r*w]
 for j in range(1,N-1):V.append((r*V[-1]+np.sqrt(j)*t*V[-2])/np.sqrt(j+1))
 h=np.array(V)@c
 for g in [2.1,2.9,3.5]:
    p=np.array([np.exp(-g*g)*g**(2*j)/factorial(j) for j in range(N)])
    for L in [9,17,31]:
        print(s,g,L,h[:L]@h[:L],1/(h[:L]**2/p[:L]).sum())
