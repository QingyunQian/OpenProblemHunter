import numpy as np
from scipy.optimize import brentq
from math import log,sqrt,pi
a=2*7.8e-36*1.380649e-23*300/1.054571817e-34**2*1e-12/17
# match the quoted linear slope and D0 through longitudinal quantization
D0=(2*(7*pi)**2/(a*1000))**(1/3)
def tr(k,height,dx=.01,width=3.7,exact=True):
    sigma=width/(sqrt(2*log(10))-sqrt(2*log(10/9)))
    x=np.arange(-14+dx/2,14,dx)
    D=height*np.exp(-.5*(x/sigma)**2)
    U=(7*pi/D0)**2*((1-D*.001/D0)**(-2)-1) if exact else a*D
    # reverse propagation of unit transmitted wave and its derivative
    q=np.sqrt(k*k-U+0j)
    c=np.cos(dx*q)
    b=dx*np.sinc(q*dx/pi)
    t=-b*q*q
    v=1+0j
    w=1j*k
    for ci,bi,ti in zip(c,b,t): v,w=ci*v-bi*w,ci*w-ti*v
    inc=.5*(v+w/(1j*k))
    rev=.5*(v-w/(1j*k))
    T=abs(inc)**-2
    if abs(T+abs(rev/inc)**2-1)>1e-8:raise ArithmeticError('flux')
    return T
print('a D0',a,D0)
for height in [20,25,30,35,45,60]:
    f=lambda k:tr(k,height)-.5
    k=brentq(f,1,7)
    T=tr(3,height)
    ff=tr(3,height,.005)
    tt=[tr(3,height,width=w) for w in [3.6,3.8]]
    if abs(T/ff-1)>.001 or abs(f(k))>1e-7:raise RuntimeError('mesh or root')
    print(height,'k50, T3, linear, width extremes, relative mesh, attempts bound',k,T,tr(3,height,exact=False),*tt,abs(T/ff-1),min(1,103*T))
