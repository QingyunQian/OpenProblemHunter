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
print("both branch points and both time orders verified")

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
