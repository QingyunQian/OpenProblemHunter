# SPDX-License-Identifier: Apache-2.0
from math import sinh,tanh
def F(x):return (x/(2*sinh(x/2)))**2
def S(x):return F(x)*(x/tanh(x/2)-1)
def quantities(T,R=35,r=1):
    x=731/T
    y=x/1024
    q=R*T/(7+R*T)
    G=r*F(y)+(1-r)*F(x)
    H=r*S(y)+(1-r)*S(x)
    direct=F(x)+r*sum(F(x/2**j)*tanh(x/2**(j+1))**2 for j in range(1,11))
    if abs(direct-G)>1e-12:raise ArithmeticError
    return T*q*G,q*(H+(1-q)*G)
def curvature(T):
    x=731/(T*1024)
    q=35*T/(7+35*T)
    L=x/tanh(x/2)
    xp=F(x)*((2-L)*(L-1)+L-2*F(x))
    return q*(-xp+2*(1-q)*(S(x)-q*F(x)))/T
for T in (7,20,100,245,500,700):
    print('T',T,'slope / A for r=1,0.8,1.2',' '.join('%.9f'%quantities(T,35,r)[1] for r in (1,.8,1.2)), 'curvature/A %.9g'%curvature(T))
print('control R7=1 at 7 K, slope/A %.8f'%quantities(7,1)[1])
for j in range(1401):
    T=7+693*j/1400
    dt=1e-5*T
    a,b=quantities(T+dt)
    c,d=quantities(T-dt)
    g=quantities(T)[1]
    if not (1-1/36**2<=g<=1+(731/7168)**2/12 and abs((a-c)/(2*dt)-g)<1e-8 and abs((b-d)/(2*dt)-curvature(T))<1e-9):raise ArithmeticError
print('1401 slope and curvature comparisons passed')
