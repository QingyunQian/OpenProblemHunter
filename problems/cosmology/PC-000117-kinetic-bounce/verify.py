"""PC-117. Dimensionless algebra and a smooth finite conversion. Python, scipy, sympy."""
from math import pi, log, exp, sqrt, gamma
import sympy as sp
from scipy.integrate import solve_ivp

# Set T=M=mu=1, s=t/T.
s=sp.symbols("s", real=True)
H=s/(3*(1+s*s))
X=1/(3*(1+s*s))
U=-3*X**2
phidot=12*X**2
psidot=sp.sqrt(2*X)
for residual in (3*H**2-X-U, 2*H.diff(s)+2*X-phidot,
                 U.diff(s)-3*H*phidot, psidot.diff(s)+3*H*psidot,
                 3*H**2-X*(1-3*X)):
    assert sp.simplify(residual)==0
print("background identities and modified Friedmann law OK")

# Quadratic action coefficients, DGQ (2.25)-(2.26).
x,Y=sp.symbols("x Y", positive=True)
e=3-3*x
p=3+3*x
d=p-e
def eta(y):
    return -6*x*(1+x)*y.diff(x)/y
h=eta(e)
j=eta(p)
A1=p*(d+6)
A2=3*p**2*(d+3)
B1=p*(6+3*d+h-j)-d*(6+2*d+h+j)
B2=p*(3*p*(3+d+h-j)-4*d*(3+d)-3*d*h)
print("A1,A2,B1,B2:", *(sp.factor(i) for i in (A1,A2,B1,B2)))
# Y = k^2/(3 epsilon_psi Hconf^2).
D=(3*p*Y)**2+A1*3*p*Y+A2
B=(3*p*Y)**2+B1*3*p*Y+B2
for poly in (D, 3*D-B, 3*B-D):
    assert min(sp.Poly(sp.cancel(poly),x,Y).coeffs())>0
print("coefficient-wise 1/3 <= cs^2 <= 3 OK")

# Independent CMC first-order reduction, T=M=mu=1.
# Y=P_k^2/(3m), so at fixed comoving k it has dY/ds = 4 H Y.
def dt(y):
    return sp.diff(y,s)+4*H*Y*sp.diff(y,Y)
m=X
P2=3*m*Y
L=P2+3*m
J=H**2*P2/m+m*(1+3*m)
A=H*P2/m
S=P2/m-4*P2/L
W=H*(3+S)
assert sp.cancel(3*H.diff(s)/phidot-3*(1-s**2)/4)==0
assert sp.cancel(m+H.diff(s)+3*H**2-m*(1+3*m))==0
assert sp.cancel(L/J-(3*(1+x)*(1+Y)/(1+Y+2*x)).subs(x,s**-2))==0
assert sp.cancel(A-W-dt(J)/J-(3*H+dt(L)/L-dt(J)/J))==0
omega2=dt(A)+J*S-A*(W+dt(J)/J)
assert sp.cancel(omega2-P2*sp.cancel(B/D).subs(x,s**-2))==0
print("CMC constraints independently reproduce normalization, friction and frequency OK")

# Leading stretched-time UV equation in comoving gauge.
q=sp.symbols("q",real=True)
f=(q+sp.I)*sp.exp(-sp.I*q)
assert sp.simplify((q*q+2)*f.diff(q,2)-2*q*f.diff(q)+(q*q+6)*f)==0

# Pulse with independent variable l=log(rho_d/X). X and radiation in rho_d units.
def g(l):
    if l<=0 or l>=8:
        return 0.
    return 6*exp(1-16/(l*(8-l)))
def rhs(l,v):
    N,R=v
    w=g(l)
    return (1/(6+2*w), (-4*R+2*w*exp(-l))/(6+2*w))
res=solve_ivp(rhs,(0,8),(0.,0.),rtol=1e-12,atol=1e-15,method="DOP853",max_step=.025)
assert res.success
N,R=res.y[:,-1]
C=R*exp(4*N)
print("Delta N, R_e/rho_d, R_e/X_e, C:", *(f"{f:.10g}" for f in (N,R,R*exp(8),C)))
# Integrate separately in N with log shifted threshold and compare final radiation slice.
def Nrad(delta):
    def ODE(n,y):
        l,r=y
        w=g(l)
        return (6+2*w,-4*r+2*w*exp(delta-l))
    # Initially X/rho_d0=exp(1).
    sol=solve_ivp(ODE,(0,3),(delta-1,0.),rtol=2e-12,atol=1e-16,max_step=.01,method="DOP853")
    l,r=sol.y[:,-1]
    assert sol.success and l>8
    return 3+log(r/1.e-10)/4
ds=.05
n0=Nrad(0.)
nn=Nrad(-ds)
np=Nrad(ds)
slope=(np-nn)/(2*ds)
curv=(np+nn-2*n0)/ds**2
print("dN/d(log rho_d), second difference:", f"{slope:.11g}",f"{curv:.5g}")
assert abs(slope-1/12)<1.e-9 and abs(curv)<1.e-7

# Reduced Planck units, a_b=1. Radiation equilibration at end of pulse.
T=1.e9
rhob=1/(3*T*T)
d0=1.e-12*rhob
ae=exp(N)*(rhob/d0)**(1/6)
Tr=(30*d0*R/(106.75*pi*pi))**.25
T0=2.34865e-13/2.435e18
a0=ae*Tr/T0*(106.75/3.91)**(1/3)
Mpc=3.08567758e22*2.435e18/1.973269804e-16
K=.05*a0*T/Mpc
He=sqrt(d0*(exp(-8)+R)/3*(1-d0*(exp(-8)+R)/rhob))
nu=2-.970/2
As=exp(3.052)*1.e-10
P=2**(2*nu-3)*gamma(nu)**2/pi**3*K**(3-2*nu)/T**2
lam=sqrt(P/As)/12
print("a_e, T_r/M, k*T pivot, max k/(a_e H_e), Lambda*T, T_r/Lambda:")
print(*(f"{a:.8g}" for a in (ae,Tr,K,6*K/T/(ae*He),lam*T,Tr/lam)))
assert 6*K/T/(ae*He)<1.e-13 and lam/Tr>30
assert 3.052-3.044<.014 and abs(3.052-3.062)<.012
print("sqrt(P_chi)/Lambda, A_s, nominal short-scale energy ratio at rho_d:")
print(*(f"{a:.8g}" for a in (sqrt(P)/lam,As,3*(rhob/d0)**(1/3)/T**2)))
# Dissipation matrix and reference-patch bare noise at volume H_d^-3.
v,vr,theta,rate=sp.symbols("v vr theta rate", positive=True)
b=sp.Matrix([1,-v,0])
mob=theta*rate*b*b.T
assert mob*sp.Matrix([v,1,vr])==sp.zeros(3,1)
assert sp.simplify(mob*sp.Matrix([0,1/theta,0])-sp.Matrix([-rate*v,rate*v*v,0]))==sp.zeros(3,1)
Hd=sqrt(d0/3)
noise=sqrt(4*d0**.25*Hd**3/(exp(-8)*d0))
print("energy-tangent mobility OK, direct fractional momentum noise scale:",f"{noise:.7g}")
assert noise<3.e-10
print("OK")
