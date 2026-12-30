from verify_all import eps_fiebig_damped,bond_n_fundamental,HBAR_C_EV_UM,HBAR2_OVER_2M0_EV_UM2,eps_kurosawa_lossless,FIEBIG_1993
from math import sin,cos,atan,exp,radians,pi,sqrt
from cmath import sqrt as root, exp as cexp
from scipy.optimize import brentq
s=sin(radians(49))
b=atan(5.2069/3.2495*sqrt(13/3))
def mismatch(e,t):
    p,z=eps_kurosawa_lossless(e,FIEBIG_1993)
    if t is None:return p*(1-s*s/z)-(1.97**2-s*s)
    return p*z/(z*cos(t)**2+p*sin(t)**2)-1.97**2
print('Snell, direct, swapped',*[brentq(mismatch,3.3935,3.4205,args=(t,)) for t in [None,radians(49),radians(41)]])
def slab(e,cut):
    p,z=eps_fiebig_damped(e)
    no=bond_n_fundamental(e)[0]
    a,d=(no,root(p*z/(z*cos(b)**2+p*sin(b)**2))) if cut else (sqrt(no**2-s*s),root(p*(1-s*s/z)))
    if d.imag<0:d=-d
    k=e*500/HBAR_C_EV_UM
    return abs((cexp(1j*k*a)-cexp(1j*k*d))/(d-a))**2
f,g=slab(3.4048,False),slab(3.4338,False)
h=slab(3.4048,True)
u=(4*1e17*8*pi*(sqrt(HBAR2_OVER_2M0_EV_UM2/(.8*.0165))*1e-4)**3)**2
print('bulk DX,bulk C,cut DX',f,g,h)
print('ratio, source only, propagated',f/g,u,u*f/g)
print('cut/bulk, with sine^2',h/f,h/f*(sin(b)*bond_n_fundamental(3.4048)[0]/s)**2)
print('128K',1/(1+30*exp(-.0165/(128*8.617333262e-5))))
