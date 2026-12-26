"""Entropy per density in kB, densities in units of 1e11 cm^-2, temperature in K."""
import numpy as np
from scipy.special import expit, erf
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
from math import pi
C=7.31
P=[(3.,4.86,1.035,.567),(12.,1.19,1.54,.67),(26.,1.07,2.52,.94)]
def f(y): return y/np.expm1(y)-np.log(-np.expm1(-y))
def M(x):return 1+.995/(1+(x/1.75)**10)*np.cos(pi*.5*np.clip((x-2.4)/.9,0,1))**2
def correction(x,T,N):
    # Difference of fermionic entropies in units kB * n0
    a,u=leggauss(N)
    z=(a+1)/2
    w=min(.65,C*x/2)
    E=C*x+w*np.concatenate([-z,z])
    wt=w/2*(M(x)-1)*np.tile(u*(1-2*z),2)/C
    def number(mu):return T/C*np.logaddexp(0,mu/T)+wt@expit((mu-E)/T)-x
    m0=T*np.log(np.expm1(C*x/T))
    mu=brentq(number,m0-4,m0+4,xtol=1.e-14)
    def sh(y):return np.logaddexp(0,-np.abs(y))+abs(y)*expit(-abs(y))
    # change in bare entropy from the shift in chemical potential
    return (mu-m0)/2/C*(u@sh(((mu+m0)/2+(mu-m0)/2*a)/T))+wt@sh((E-mu)/T)
def extra(x,T):
    y=x if x>=.35 else 2*x*x/.35-x**3/.35**2
    dy=1 if x>=.35 else 4*x/.35-3*x*x/.35**2
    s=0
    for D,A,b,w in P:
        z=(y-b)/w
        t=D*np.exp(-.42*erf(z))/T
        s+=dy*A*np.exp(-z*z)*(t/(2*np.cosh(t/2)))**2
    return s
def implied(x,T,s):return brentq(lambda m:f(C*x/T/m)-s,.1,25)
X=[.4,.65,1,1.4,1.8,2.3,2.8,4,6]
print("density",X)
print("mF",*[round(M(x),3) for x in X])
for T in [2.4,2.5,2.8,3.5,4.8,7,10,15.2,26]:
    row=[];ent=[];ctrl=[]
    for x in X:
        def d(h,N):return (correction(x+h,T,N)-correction(x-h,T,N))/(2*h)
        z=d(.00005,48)
        if abs(z-d(.0001,24))>2.e-7:raise ValueError("derivative",x,T)
        s=f(C*x/T)+z
        ent.append(s+extra(x,T))
        row.append(implied(x,T,ent[-1]))
        ctrl.append(implied(x,T,s) if s>0 else np.nan)
    print(T,"dS/dn",np.round(ent,6))
    print("mass",np.round(row,3),"ratio at n=1",round(row[2]/M(1),3),"without modes",round(ctrl[2],3))
