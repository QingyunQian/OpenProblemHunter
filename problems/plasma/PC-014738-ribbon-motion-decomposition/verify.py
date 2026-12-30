"""Differentiate a flux-preserving ribbon map and independently trace its field."""
import numpy as np
from scipy.integrate import solve_ivp
from math import sin, cos, exp, pi, sqrt
J=np.array([[0.,-1.],[1.,0.]])
w=600.
C=np.array([100.,0.])
K=1.5
S=np.array([[1.,K],[0.,1.]])
W=np.array([70.,0.])
def rotation(a):
    return np.array([[cos(a),-sin(a)],[sin(a),cos(a)]])
def transform(x,t,twist,rate):
    c=t*C
    y=x-c
    return W*t+S@(c+rotation((twist+rate*t)*exp(-y@y/(2*w*w)))@y)
def exact(x,twist,rate):
    e=exp(-x@x/(2*w*w))
    R=rotation(twist*e)
    z=R@x
    L=R-np.outer(J@z,x)*twist*e/w**2
    v=(np.eye(2)-L)@C+rate*e*J@z
    assert abs(np.linalg.det(L)-1)<1.e-12
    return W+S@v
def trace(x,t,twist,rate):
    y=x.copy()
    # Independent normalized z coordinate on each interval. The integrated
    # potential is computed at fixed space positions along the traced line.
    def evolve(z,u,slab):
        f=2*sin(pi*z)**2
        if slab==0:
            p=u[:2]-C*t
            A=twist+rate*t
            e=exp(-p@p/(2*w*w))
            return f*np.r_[A*e*(J@p),-w*w*e*rate-A*e*(p@C)]
        return f*np.r_[W[0]*t+K*u[1],0.,-W[0]*u[1]]
    u=np.r_[y,0.]
    for slab in range(2):
        u=solve_ivp(evolve,(0,1),u,args=(slab,),rtol=2.e-11,atol=1.e-10,method='DOP853').y[:,-1]
    return u
def inverse(y,t,twist,rate):
    v=np.linalg.solve(S,y-W*t)-C*t
    return C*t+rotation(-(twist+rate*t)*exp(-v@v/(2*w*w)))@v
def grad(y,twist,rate):
    g=[]
    for shift in (.01*np.eye(2)):
        vs=[trace(inverse(y+s,0,twist,rate),0,twist,rate)[2] for s in [shift,-shift]]
        g.append((vs[0]-vs[1])/.02)
    return J@np.array(g)
for x,tw,rate in [(np.zeros(2),pi/2,0.),(np.array([0.,600.]),0.,.3),
                  (np.array([460.,300.]),3.,.1),(np.array([200.,-450.]),-4.,-.15)]:
    Y=transform(x,0,tw,rate)
    assert np.linalg.norm(Y-trace(x,0,tw,rate)[:2])<2.e-6
    dv=exact(x,tw,rate)
    fd=(transform(x,.0001,tw,rate)-transform(x,-.0001,tw,rate))/.0002
    field=grad(Y,tw,rate)
    print("label, twist, rate, velocity, residual, voltage-test error",
          x,round(tw,6),rate,np.round(dv,5),np.round(dv-W,5),round(np.linalg.norm(field-dv),8))
    assert np.linalg.norm(dv-fd)<1.e-5 and np.linalg.norm(field-dv)<2.e-4
print("Geometric center, fixed label at center", (W+S@C)[0],exact(np.zeros(2),pi/2,0.)[0])
print("Rotation rate required at 600 km for residual 70 and 1800 km/s:",
      70*sqrt(exp(1))/w,1800*sqrt(exp(1))/w)
print("Frame intervals for < half-width displacement at 1800 km/s",480/3600,1200/3600)
print("PASS")

# Time-dependent unit-Jacobian translations, equal endpoints at t=0.
for shift in [-2.,0.,3.]:
    u=np.array([.4,-.1])
    B=np.array([.3,.2])
    e=np.array([1.,0.])
    for h in (1.e-4,1.e-6):
        ref=((B+shift*e)*h-(B+shift*e)*(-h))/(2*h)
        res=u-ref
        assert np.linalg.norm(ref+res-u)<1.e-12 and abs(res[0]-(.1-shift))<1.e-12
    print('reference tangent, local tangent, sum',ref[0],res[0],u[0])
