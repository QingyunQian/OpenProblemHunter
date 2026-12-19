import numpy as np
from scipy.integrate import solve_ivp
def F(a):return 10*((1-a**7)/7-a**5*(1-a*a)/2)/(1-a**5)**2
a=.85
A=(1-a**5)/15
B=A*A*F(a)
for w in [.02,.05]:
    u,v=solve_ivp(lambda r,y:[y[1],1j*w*y[0]-4*y[1]/r],(a,1),[1+0j,0j],rtol=1e-12,atol=1e-14).y[:,-1]
    b=-v/(3*u+v)
    L,M=-b.imag/w,-b.real/w**2
    q=w/6
    assert abs(L-A)<=q*q/(1-q*q)/15 and abs(M-B)<=q*q/(1-q*q)/90
    print(w,L,M,M/L**2,F(a))
