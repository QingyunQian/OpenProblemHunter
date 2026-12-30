"""A collinear finite section of the two crossed time orders in a 3D box."""
from itertools import combinations_with_replacement as cwr
from math import pi, sqrt, prod
import numpy as np
import sympy as s

u,M,m,t = s.symbols("u M m t", positive=True)
q2=((u-(M+m)**2)*(u-(M-m)**2))/(4*u)
assert s.simplify(2*M*M+2*m*m-u+4*q2 - (M*M-m*m)**2/u)==0
A=2*M*M+2*m*m-u-M*M+2*q2
B=2*q2
assert s.factor(A-B)==M**2+2*m**2-u
assert s.simplify(A+B-((M*M-m*m)**2/u-M*M))==0
# Match the two time orders to the covariant propagator on energy shell.
r,w=s.symbols('r w')
assert s.cancel((1/(w-r)-1/(w+r))/(2*r)-1/(w*w-r*r))==0
# Symbolic check of the Dirac propagator time-ordered decomposition in metric (+---).
r0,r1,r2,r3,er=s.symbols('r0 r1 r2 r3 er')
I2=s.eye(2)
Z2=s.zeros(2)
sx=s.Matrix([[0,1],[1,0]])
sy=s.Matrix([[0,-s.I],[s.I,0]])
sz=s.Matrix([[1,0],[0,-1]])
g0=s.BlockMatrix([[I2,Z2],[Z2,-I2]]).as_explicit()
g1=s.BlockMatrix([[Z2,sx],[-sx,Z2]]).as_explicit()
g2=s.BlockMatrix([[Z2,sy],[-sy,Z2]]).as_explicit()
g3=s.BlockMatrix([[Z2,sz],[-sz,Z2]]).as_explicit()
rvec_dot_g=r1*g1+r2*g2+r3*g3
P_plus=er*g0-rvec_dot_g+M*s.eye(4)
P_minus=er*g0+rvec_dot_g-M*s.eye(4)
lhs=(P_plus/(r0-er)+P_minus/(r0+er))/(2*er)
rhs=(r0*g0-rvec_dot_g+M*s.eye(4))/(r0**2-er**2)
assert s.simplify(lhs-rhs)==s.zeros(4)
print("both branch points and both time orders (scalar and Dirac) verified")

# Keep pion momenta 0,+/-1 and enough baryon modes for all exchange entries.
M,m,E,g=4.,1.,6.5,3.
L=2*pi/sqrt(3)
P=(-1,0,1)
en=lambda a:sqrt(M*M+3*a*a)
ep=lambda a:sqrt(m*m+3*a*a)
R=list(cwr(P,2))
plus=list(cwr(P,3))
minus=[(a,b,-a-b-k,k) for a,b in cwr(range(-2,3),2) for k in P]
W=np.zeros((len(R),len(plus)+len(minus)))
for i,pp in enumerate(R):
    n=-sum(pp)
    for b in P:
        r=n-b
        j=plus.index(tuple(sorted((*pp,b))))
        W[i,j]+=g*sqrt((1+pp.count(b))/(8*L**3*en(n)*en(r)*ep(b)))
    for p in set(pp):
        k=sum(pp)-p
        for a in range(-2,3):
            r=p-a
            j=minus.index((*sorted((n,a)),r,k))
            W[i,len(plus)+j]+=g*sqrt(pp.count(p)*(1+(a==n))/
                                          (8*L**3*en(a)*en(r)*ep(p)))
E3=np.array([en(-a-b)+ep(a)+ep(b) for a,b in R])
E4=np.array([en(-sum(q))+sum(map(ep,q)) for q in plus]+
            [en(a)+en(b)+en(r)+ep(k) for a,b,r,k in minus])
H=np.block([[np.diag(E3),W],[W.T,np.diag(E4)]])
n=len(R)
def eff(z):
    return (W/(z-E4)) @ W.T
def mat(z):
    return np.diag(z-E3)-eff(z)
s2=(E-ep(1))**2-3.
assert (M*M-m*m)**2/M**2 < s2 < M*M+2*m*m
print(f"3- and 4-body dimensions {n} {len(E4)}, spectator s2 {s2:.2f}")
# Unique shared spectator k=+1.
k,p,f=1,0,-1
a,b=-k-p,-k-f
i,j=R.index((p,k)),R.index((f,k))
r=a-f
dp=E-ep(k)-ep(p)-ep(f)-en(r)
dm=E-ep(k)-en(a)-en(b)-en(r)
factor=g*g/(L**3*sqrt(16*en(a)*en(b)*ep(p)*ep(f))*2*en(r))
assert np.allclose(eff(E)[i,j],factor*(1/dp+1/dm),rtol=1e-12,atol=1e-16)
print("crossed matrix element %.10g" % eff(E)[i,j])
def logdet(A):
    return np.linalg.slogdet(A)
sg,l=logdet(E*np.eye(len(H))-H)
st,h=logdet(mat(E))
assert sg==st*prod(np.sign(E-E4))
assert abs(l-h-np.log(abs(E-E4)).sum())<1e-11
for eig in np.linalg.eigvalsh(H)[:n]:
    if eig<min(E4)-1e-5:
        assert min(abs(np.linalg.eigvalsh(mat(eig))))<1e-10
z=E+0.03j
G=np.linalg.inv(z*np.eye(len(H))-H)
assert np.max(abs(G[:n,:n]-np.linalg.inv(mat(z))))<1e-12
D=1/(z-E3)
T=np.linalg.solve(np.eye(n)-eff(z)*D,eff(z))
assert np.max(abs(G[:n,:n]-np.diag(D)-D[:,None]*T*D))<1e-12
print("determinant, below-threshold roots, complex resolvent and transition equation passed")

# Toy finite-parameter check with nonzero U_33, U_34, and U_44 on the same 6+55 section.
# This tests the algebraic inverse relation det(1 - U_L G_{0,L}) = 0 -> parameter fit -> T = U + U G0 T
# on the collinear scalar toy model (it is not a physical 3D spin-1/2 Npipi fit).
Lam=4.0
q2_3=np.array([3.0*(a*a+b*b+(a+b)**2) for a,b in R])
u_reg=np.exp(-q2_3/(Lam*Lam))
# Spectator-assisted 3->3 background term (diagonal + mild rank-1 pair coupling) + 3-body contact c3 * u u^T.
c2_bg,c3_true,delta4=0.05,0.15,0.02
U33_bg=c2_bg*np.diag(u_reg**2)
U33_full=U33_bg+c3_true*np.outer(u_reg,u_reg)
U44_full=delta4*np.eye(len(E4))
D_full=np.concatenate([E3,E4])
U_full=np.block([[U33_full,W],[W.T,U44_full]])
H_full=np.diag(D_full)+U_full
# 1. Verify det(E - D - U_L) == det(E - D) * det(1 - U_L G_{0,L}(E)) away from free poles.
G0_E=np.diag(1.0/(E-D_full))
sg_f,ld_f=logdet(E*np.eye(len(H_full))-H_full)
sg_1,ld_1=logdet(np.eye(len(H_full))-U_full @ G0_E)
assert sg_f==sg_1*prod(np.sign(E-D_full))
assert abs(ld_f-ld_1-np.log(abs(E-D_full)).sum())<1e-11
# 2. Recover c3_true from a below-threshold finite-volume level E_star via Schur complement / det(1 - U_L G_{0,L}) = 0.
evals_full=np.linalg.eigvalsh(H_full)
E_star=evals_full[0]
assert E_star<min(E4+delta4)-1e-3
M_bg=np.diag(E_star-E3)-U33_bg-(W/(E_star-E4-delta4)) @ W.T
c3_fit=float(1.0/(u_reg @ np.linalg.solve(M_bg,u_reg)))
assert abs(c3_fit-c3_true)<1e-11
U33_fit=U33_bg+c3_fit*np.outer(u_reg,u_reg)
U_fit=np.block([[U33_fit,W],[W.T,U44_full]])
G0_star=np.diag(1.0/(E_star-D_full))
assert min(abs(np.linalg.eigvals(np.eye(len(H_full))-U_fit @ G0_star)))<1e-11
# 3. Verify coupled T = U + U G0 T and compressed resolvent with fitted U_fit.
G0_z=np.diag(1.0/(z-D_full))
T_full=np.linalg.solve(np.eye(len(H_full))-U_fit @ G0_z,U_fit)
G_full=np.linalg.inv(z*np.eye(len(H_full))-np.diag(D_full)-U_fit)
assert np.max(abs(G_full-(G0_z+G0_z @ T_full @ G0_z)))<1e-12
U_eff_z=U33_fit+(W/(z-E4-delta4)) @ W.T
assert np.max(abs(G_full[:n,:n]-np.linalg.inv(np.diag(z-E3)-U_eff_z)))<1e-12
print(f"toy finite-parameter fit c3={c3_fit:.12f} (true {c3_true:.2f}), det(1-U_L G0_L) and coupled T=U+U G0 T passed")
# Minimal pole test and explicitly moving bare isobar.
for P0,k0 in [(0.,0.),(1.,1.),(1.,-2.),(2.,0.),(-2.,3.)]:
    m0=5.
    mov=sqrt(m0**2+(P0-k0)**2)
    spectator=sqrt(1.+k0**2)
    zz=3.+.23j
    block=np.array([[zz-2.,-.4],[-.4,zz-spectator-mov]])
    assert abs(1/np.linalg.inv(block)[0,0]-(zz-2.-.16/(zz-spectator-mov)))<1e-12
    assert (mov==m0)==(P0==k0)
    if mov!=m0:
        assert abs(1/(zz-spectator-mov)-1/(zz-spectator-m0))>1e-7
print('Moving Delta Schur denominators: 5 passed')
