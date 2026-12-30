import numpy as np
from scipy.special import jn_zeros,j0,j1,k0,k1
from scipy.integrate import quad
from scipy.optimize import brentq
g=5/3
kb=1.380649e-16
mp=1.6726219e-24
m=.6
L=20*6.957e10
a=.06*L
j=jn_zeros(0,1)[0]
P=10800.
cs=lambda t:(g*kb*t/(m*mp))**.5
print('j,a,phase speed',j,a,2*L/P)
for temp in (10e6,50e6,142e6):
    c=cs(temp)
    print('T,cs,max period,minimum a/L,minimum L/solar for .06',temp,c,2*np.pi*a/(j*c),P*j*c/(2*np.pi*L),P*j*c/(2*np.pi*.06*6.957e10))
    assert 2*np.pi*a/(j*c)<P
print('T allowed at most', (2*np.pi*a/(j*P*cs(1)))**2)
# Variational quotient for structured interiors. Dimensionless a=1, total pressure=1.
# Interface coordinates, five trial functions and a saturation check.
I=lambda f:quad(f,0,1,epsabs=1e-12)[0]
assert abs(I(lambda r:r*(j*j0(j*r))**2)/I(lambda r:r*j1(j*r)**2)-j*j)<1e-10
for h in [0,.4,.9]:
    gas=lambda r:1-h*(.4+.5*r*r)
    den=lambda r:g*gas(r)/(1+r*r)
    field=lambda r:2*(1-gas(r))
    om=4
    k=.7
    def H(r):return field(r)+g*gas(r)*om**2/(om**2-k*k*(1+r*r))
    for b in [1,2,j,3,5]:
        q=I(lambda r:r*(H(r)*(b*j0(b*r))**2+k*k*field(r)*j1(b*r)**2))/I(lambda r:r*den(r)*j1(b*r)**2)
        assert q>=j*j-1e-9
    print('structured tests',h,'pass')
# Independent full cylinder eigenmode in dimensionless units
# rho_i=1, ci=1, vAi=1.2. Same B and p outside. Contrast 3600.
k=np.pi*.06
def m2(w,c,v):
    return ((w*w-(k*c)**2)*(w*w-(k*v)**2))/((v*v+c*c)*w*w-k*k*c*c*v*v)
# increase contrast so exterior phase speed exceeds interior body eigenfrequency
contrast=3600
def matching(w):
    u=np.sqrt(m2(w,1,1.2))
    v=np.sqrt(-m2(w,60.,72.))
    return -u*j1(u)/((w*w-(k*1.2)**2)*j0(u))+v*k1(v)*contrast/((w*w-(k*48.)**2)*k0(v))
start=brentq(lambda w:m2(w,1,1.2)-j**2,2,5)
end=brentq(lambda w:m2(w,1,1.2)-jn_zeros(1,1)[0]**2,4,7)
root=brentq(matching,start+1e-6,end)
print('trapped check, w, residual, period / bound',root,matching(root),j/root)
assert abs(matching(root))<1e-7 and root>j
