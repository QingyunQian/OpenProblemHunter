"""PC-3509. Prediction and tests on fixed physical wave number intervals."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

def ep(x,g,b):
    h=x*x+g*g
    return x**3/h**2*(h**-1.5+b/h**2)
def rms(g,b):
    v=[]
    for p in (0,2):
        v.append(quad(lambda x:x**p*ep(x,g,b),0.,1.,epsabs=1.e-11,epsrel=1.e-11)[0])
    return np.sqrt(v[1]/v[0])
def solve(b,z=2.):
    return brentq(lambda g:rms(g,b)-1/(2*np.pi*z),.001,.4)
def water(q,H=100.,depth=0.,mass=0.):
    u=q*H/2.
    v=q*depth/2.
    smooth=1. if depth==0 else np.sinh(v)/v
    return (1-smooth/np.cosh(u))**2/(q*(q*q+mass*mass))
def slope(fun,a,b,n=801):
    y=np.linspace(np.log(a),np.log(b),n)
    x=np.log(fun(np.exp(y)))
    t,c=np.polyfit(y,x,1)
    return [-t, abs(x-t*y-c).max(),-(x[-1]-x[0])/(y[-1]-y[0])]
def fmt(arr):return ' '.join('%.6g'%a for a in arr)
def main():
    print('cell: b xi/l g 4g beta maxln secant [both intervals]')
    for z in [2.,1.8,2.2]:
        for b in [0.,.1,.25,.5,1.,2.,1.e6]:
            g=solve(b,z)
            assert abs(rms(g,b)*2*np.pi*z-1)<1.e-8
            f=lambda x:ep(x,g,b)
            print(fmt([b,z,g,4*g,*slope(f,.2,.4),*slope(f,.6,.8)]))
    print('confinement: H L a depth mass beta maxln secant')
    for H,L,a,d,mu in [(100,126,10,0,0),(100,125,10,0,0),(100,110,10,0,0),
                       (100,142,10,0,0),(100,126,10,25,0),(100,126,10,35,1/126),
                       (150,133,10,0,0),(200,146,10,0,0),(100,126,8,0,0),
                       (100,126,12,0,0),(30,126,10,0,0),(60,126,10,0,0)]:
        print(fmt([H,L,a,d,mu,*slope(lambda q:water(q,H,d,mu),2*np.pi/L,2*np.pi/a)]))
    print('bounds q, inverse micron',fmt([2*np.pi/L for L in (125,126,10)]))
if __name__=='__main__': main()
