"""Exact polynomial identity tests with charge, longitudinal field and transverse drive."""
import sympy as s
x,y,z,t=s.symbols('x y z t')
q=[x,y,z]
r=s.Matrix(q)
I=s.eye(3)
Z=s.zeros(3,1)
def curl(A):
    return s.Matrix([A[(i+2)%3].diff(q[(i+1)%3])-A[(i+1)%3].diff(q[(i+2)%3]) for i in range(3)])
def grad(h):
    return s.Matrix([h.diff(v) for v in q])
def div(T):
    return sum((T[:,j].diff(v) for j,v in enumerate(q)),Z)
def orbit(T):
    return s.Matrix.hstack(*[r.cross(T[:,j]) for j in range(3)])
def stress(E,B):
    return I*(E.dot(E)+B.dot(B))/2-E*E.T-B*B.T
def ck(label,v):
    assert v.applyfunc(s.expand)==s.zeros(*v.shape),label
    print(label,'OK')

def evaluate(A,E,J,K):
    B=curl(A)
    rho=sum(E[i].diff(q[i]) for i in range(3))
    ck('curl equation',E.diff(t)-curl(B)+J)
    ck('potential rate',A.diff(t)+E-K)
    ck('transverse potential',s.Matrix([sum(A[i].diff(q[i]) for i in range(3))]))
    p=A.jacobian(q).T*E
    # T_lj uses partial_l A cross B.
    T=s.Matrix.vstack(*[A.diff(v).cross(B).T for v in q])+I*(E.dot(E)-B.dot(B))/2
    S=E.cross(A)
    Sigma=I*B.dot(A)-B*A.T-A*B.T
    L=r.cross(p+rho*A)
    Lam=orbit(T)+A*B.T+r.cross(A)*J.T-r.cross(K)*E.T
    spin=-J.cross(A)+E.cross(K)
    f=-rho*E-J.cross(B)+E.cross(curl(K))
    ck('spin equation',S.diff(t)+div(Sigma)-spin)
    ck('orbital equation',L.diff(t)+div(Lam)-r.cross(f)+spin)
    ck('density improvement',S+L-r.cross(E.cross(B))-div(r.cross(A)*E.T))
    ck('total Maxwell equation',r.cross(E.cross(B)).diff(t)+div(orbit(stress(E,B)))-r.cross(f))
    return S,L,Sigma,Lam,spin

W=curl(s.Matrix([t**3*x*y*z**2+t*x**4*y+z**4*y*t**2,
                 t**2*y**4*z+t*x**2*z**3+x**4*z,
                 x**3*y**2*t**3+y**3*z**2*t+z**5*x*t**2]))
phi=t*x*y**2+z*t**2*x+t**3*z**2
A=curl(W)
C=W.diff(t)
B=curl(A)
ET=-curl(C)
EL=-grad(phi)
E=ET+EL
J=curl(B)-E.diff(t)
rho=sum(E[i].diff(q[i]) for i in range(3))
K=C.diff(t)+B
S,L,Sigma,Lam,se=evaluate(A,E,J,EL)
U,R,Su,La,sm=evaluate(C,B,Z,K)
R+=r.cross(EL.cross(B))
La+=orbit(stress(E,B)-stress(ET,B))
torque=r.cross(rho*E+J.cross(B))
ck('corrected rotated orbital equation',R.diff(t)+div(La)+torque+sm)
ck('dual total',((S+L+U+R).diff(t)+div(Sigma+Lam+Su+La))/2+torque)
P=curl(B).integrate(t)-E
ck('bound current',P.diff(t)-J)
ck('bound charge',s.Matrix([rho+sum(P[i].diff(q[i]) for i in range(3))]))
ell=r.cross(P.cross(B))
flux=-r.cross(E)*P.T
fd=E.jacobian(q).T*P
ck('dipole partition',torque-ell.diff(t)-div(flux)-r.cross(fd)-P.cross(E))
p={x:1,y:-2,z:3,t:2}
for name,v in [('spin electric',se),('spin rotated',sm),('torque',torque),('dipole spin',P.cross(E))]:
    val=v.subs(p)
    print(name,tuple(val))
    assert val!=Z

# Lorentz matter current vs shifted one. Explicit center kinetic force.
fk=fd+P.diff(t).cross(B)+P.cross(B.diff(t))
ck('kinetic center plus spin',torque-div(flux)-r.cross(fk)-P.cross(E))
ck('compensated matter',torque-ell.diff(t)+div(r.cross(E)*P.T)-r.cross(fd)-P.cross(E))
assert (r.cross(fk-fd)).subs(p)!=Z
print("kinetic correction at test point",tuple((r.cross(fk-fd)).subs(p)))
