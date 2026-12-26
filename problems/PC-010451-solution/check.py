# SPDX-License-Identifier: Apache-2.0
"""Independent checks of the selected front, creep window and delay."""
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from scipy.sparse import diags

sig=49/64
a=1-sig
F=5/8
u=.02
D=1.
R=lambda f:f*f*(f-f*f-a)
assert abs(quad(R,0,F)[0])<1e-16
for y in np.linspace(.001,F,81):
    assert abs(quad(R,0,y)[0]+y**3*(F-y)**2/5)<1e-15
print("Maxwell, high fluidity, tail prefactor",sig,F,6*D/a)
def length(q):
    return quad(lambda z:np.sqrt(5*D/2)/(z**1.5*(F-z)),q,u)[0]
for x in [40,400,4000]:
    r=brentq(lambda y:length(y)-x,1e-9,u,xtol=1e-17)
    print(x,r,x*x*r)
print("inverse aging time, t, scaled rate t*rate, target",1/(u*a),sig/a)
for t in [1000,1e4,1e5,1e6]:
    # integrate the inverse variable to avoid stiffness at long times
    inv=solve_ivp(lambda t,z:a-1/z+1/z**2,(0,t),[1/u],rtol=1e-11,atol=1e-12)
    print(t,round(float(t*sig/inv.y[0,-1]),7))
def run(h):
    n=round(400/h)
    J=diags((np.ones(n-1),-2*np.ones(n),np.ones(n-1)),[-1,0,1],format="csc")
    J=J.copy()
    J[-1,-1]=-1
    bc=np.zeros(n);bc[0]=u
    def rhs(t,y):return R(y)+D/h**2*(J@y+bc)
    sol=solve_ivp(rhs,(0.,1e4),u*np.ones(n),t_eval=[1e3,1e4],method="BDF",
           jac_sparsity=J,rtol=1e-8,atol=1e-11)
    assert sol.success
    print("h, rates at x=10,100,300 for two times")
    print(h,np.round(sig*sol.y[(np.array([10,100,300])/h).astype(int)-1,:],8))
for h in (1.,.5):run(h)
# Unstable homogeneous preparation near the separatrix
v=.15
C=lambda f:1-f+f*f
for eps in [1e-4,1e-6,1e-8]:
    T=quad(lambda x:1/(x*x*(C(v)+eps-C(x))),v,.4,epsabs=1e-7)[0]
    print("overstress, passage time",eps,round(T,4))
print("time per extra decade",round(np.log(10)/(v*v*(1-2*v)),4))
