"""Compute finite-frequency acoustic prefactor ratios in the scaling limit."""
from scipy.integrate import quad
from scipy.optimize import brentq
from math import cosh,log
def slope(a,s):
    def f(x): return x**(2+s)/(2*cosh(x/2)**2)
    v=quad(lambda x:f(x)/(x+a),0,65,weight='cauchy',wvar=a,epsabs=2.e-10,limit=300)[0]
    # independent analytic subtraction of the pole on [0,65]
    w=quad(lambda x:(f(x)-f(a))/((x-a)*(x+a)) if x!=a else 0,
           0,65,points=[a],epsabs=1.e-10,limit=300)[0]+f(a)*log((65-a)/(65+a))/(2*a)
    if abs(w-v)>3.e-7: raise ArithmeticError((a,s,v,w))
    return v/a**s
print("kT/hbaromega   ratios at s=.05,.10,.15   exponent for ratio 1.4")
for q in (10,30,100,300,1000):
    print(q,*(f'{slope(1/q,t):.6f}' for t in (.05,.1,.15)),
          f'{brentq(lambda s:slope(1/q,s)-1.4,0,.3):.7f}')
