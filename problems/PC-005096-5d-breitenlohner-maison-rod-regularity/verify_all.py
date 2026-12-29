"""PC-5096. Exact rational identities. Run with python3 verify_all.py."""
import sympy as s
from sympy import Matrix as M,diag,eye,factor as f,cancel as c
w,k,a,m,x,u=s.symbols("w k a m x u")
d=m-a*a
wp=[-d/8,d/8]
eta=diag(-1,1,-1)
Y=M([[1,0,0],[0,0,-1],[0,1,0]])
L=M([[-a/m,0,1],[1,0,0],[0,1,0]])
XLi=diag(-1,-1,1/(2*(k+d/4)))
XR=M([[-1,-a,0],[0,2*(k-d/4),0],[0,0,-1]])
Sh=L*M([[0,0,-a*m/2],[0,0,0],[0,0,d/2]])*L.inv()
Q=XLi*(eye(3)+Sh/(k-d/4))*XR
F=(-eta*Q.T).applyfunc(f)
G=M([[1,0,0],[0,2,2*w-a*a/4],[0,0,-s.Rational(1,2)]])
mm=(-eta*G.T*F.inv().subs(k,2*w)*G).applyfunc(f)
mn=(-G.inv()*F.subs(k,2*w)*G.inv().T*eta).applyfunc(f)
def res(mat,p):
    return mat.applyfunc(lambda e: f(c((w-p)*e).subs(w,p)))
A=[res(mm,p) for p in wp]
B=[res(-mn,p) for p in wp]
V=[M([m,-2*a,-a*m/4]),M([-a/2,1,(2*a*a-m)/8])]
al=[1/(4*d),-m/d]
W=[M([0,-m/8,1]),M([1,a/2,0])]
be=[-1,m/4]
gam=[]
for i in range(2):
    j=1-i
    vec=(Y+A[j]/(wp[i]-wp[j]))*eta*W[i]
    gam.append(f(vec[i]/(al[i]*V[i][i])))
K=M(2,2,lambda i,j:-gam[i] if i==j else f(V[i].dot(W[j])/(wp[j]-wp[i])))
v=1-u
sig=x+a*a*v
R=[(x-d*u)/4,(x-d*v)/4]
T=[x*v/2,(x-d)*v/2]
J=M(2,2,lambda i,j: -gam[i]*R[i]/T[i] if i==j else f(V[i].dot(W[j])/(T[i]-T[j])))
Ji=(J.adjugate()/f(J.det())).applyfunc(f)
E=f(T[0]*T[1]*J.det()/(R[0]*R[1]*K.det()))
mm0=(Y+Y*eta*M.hstack(*W)*diag(1/T[0],1/T[1])*Ji*M.hstack(*V).T*eta).applyfunc(f)
S=eta*mm0
H=S[:2,:2].inv().applyfunc(f)
Phi=(H*S[:2,2]).applyfunc(f)
g=diag(-1,(x+a*a)*u,x*v)+m/sig*M([1,-a*u,0])*M([[1,-a*u,0]])
O=M([[1,0,0],[0,1,1],[0,-1,1]])*diag(1,s.Rational(1,2),s.Rational(1,2))
gg=(O.T*g*O).applyfunc(f)
shift=(S[:2,:2]*gg[:2,2]).applyfunc(f)

def zero(*exprs):
    for ex in exprs:
        for e in (list(ex) if isinstance(ex,s.MatrixBase) else [ex]):
            val=c(e)
            if val!=0:
                raise ArithmeticError(val)
def passed(msg):
    print("PASS",msg)

zero(F-F.T,F.det()+1, mm-Y-sum((A[i]/(w-wp[i]) for i in range(2)),s.zeros(3)),
     mn-Y.inv()+sum((B[i]/(w-wp[i]) for i in range(2)),s.zeros(3)))
for i in range(2):
    j=1-i
    zero(A[i]-al[i]*V[i]*V[i].T*eta,B[i]-be[i]*eta*W[i]*W[i].T,
         V[i].dot(W[i]),(Y+A[j]/(wp[i]-wp[j]))*eta*W[i]-gam[i]*al[i]*V[i])
zero(K-M([[-2*a,4],[1,-2*a/m]]), K.det()+4*d/m, K[0,0]*K[1,1]/K.det()+a*a/d)
passed("transfer matrix, both pairs of residues, gamma and K (including a=0)")
y,U,b,tau,ss=s.symbols("y U b tau ss")
HH=M([[-y*y,-y*y*b],[-y*y*b,U/y-y*y*b*b]])
ur=M([tau/y**2-y*b*(b*tau-ss)/(2*U),y*(b*tau-ss)/(2*U)])
zero(HH*ur-M([-tau,-(ss+b*tau)/2]), HH.det()*HH-M([[y**3*U,y**3*U*b],[y**3*U*b,y**3*U*b*b-U**2]]))
h0,h1,h2,l0,l1,C0=s.symbols("h0 h1 h2 l0 l1 C0")
h=M([[h0,h1],[h1,h2]])
bl=M([l0,l1])
P=diag(1,2)
U3=eye(3)
U3[:2,2]=-bl
GG=M([[1,0,0],[0,2,2*(w+C0)],[0,0,-s.Rational(1,2)]])
ph=M([l0/2,w+C0+l1/4])
UU=eye(3)
UU[:2,2]=ph
zero(GG.T*U3.T*diag(h.inv(),h.det())*U3*GG-UU.T*diag(P*h.inv()*P,h.det()/4)*UU)
passed("both Schur signs, twist coefficients, symbolic left-axis congruence")
z=(2*x-d)*(1-2*u)/8
X=x*(x-d)
L2=u*v
D=X-a*a*d*L2
N=(x-d*u)*(x-d*v)
rho2=X*L2/4
for i in range(2):
    zero(T[i]-z+wp[i]-R[i],R[i]**2-(z-wp[i])**2-rho2)
jac=M([list(M([rho2.diff(q)/2,z.diff(q)])) for q in [x,u]])
zero(jac*diag(1/rho2,1)*jac.T-N/16*diag(1/X,1/L2))
detH=f(H.det())
zero(J.det()+d*D/(m*X*v**2),E-D/N,S-S.T,H-gg[:2,:2],detH+D/(4*sig),
     S[2,2]-detH-(Phi.T*S[:2,2])[0], -E/detH-4*sig/N,
     Phi-M([-a*m*v/(2*sig),z-a*a/8-v*(2*x*sig-m*(x+a*a))/(4*sig)]))
passed("Weyl map, BM bulk matrix, both twists, signed determinant and orbit factor")
zero(shift-M([a*m*x*L2/D,1-2*x*v*(sig-m)/D]),
     Phi.diff(x)-2*detH/X*H*shift.diff(u), Phi.diff(u)+2*detH/L2*H*shift.diff(x),
     H*shift-gg[:2,2], (shift.T*H*shift)[0]-rho2/detH-gg[2,2],
     shift.subs(u,1)-M([0,1]),shift.subs(u,0)-M([0,-1]))
passed("rational primitive, two duality equations, both axes and full Killing block")
r=s.symbols("r")
dr=M([-(x+a*a),-a,0])/(x-d)
zero(g*dr-M([1,-a*u,0]), (dr.T*g*dr)[0]+sig/(x-d))
xi=M([1,a/m,0])
zero(g.subs(x,d)*xi, (xi.T*g*xi)[0].diff(x).subs(x,d)+(1-a*a*u/m)/m,
     c(g[1,1]/u).subs(u,0)-sig.subs(u,0),c(g[2,2]/v).subs(u,1)-sig.subs(u,1))
passed("ingoing chart, horizon generator, surface gravity and endpoint polar coefficients")

# Interior split, including a singular principal block. cosines represented
# by orthogonal unit directions. No division by either principal determinant.
for J in [M([[0,2,1],[1,3,0],[1,1,2]]),M([[2,1,0],[1,3,1],[0,1,2]])]:
    assert J.det()!=0
    for r in range(4):
        W=M(3,3,lambda i,j: int((i<r)==(j<r)))
        assert J.multiply_elementwise(W).det()==J[:r,:r].det()*J[r:,r:].det()
print("Complementary minor identity at all four splits, including a singular block.")
