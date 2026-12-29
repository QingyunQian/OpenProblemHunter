"""Python 3, NumPy. Independent phase-space checks in the three-pole dielectric."""
from math import pi,sqrt,exp
import numpy as np
from numpy.polynomial import Polynomial as P
r=np.array([.125285,10.6661,18.1252])
g=np.sqrt(4*pi*np.array([.07141914,.03246304,.05539915]))*r
v=.66
freq=.08*sqrt(1-v*v)
I=np.eye(4)
Z=np.zeros_like(I)
J=np.block([[Z,I],[-I,Z]])
def H(k,R):
    H=np.diag([k*k,*R**2,1.,1.,1.,1.])
    H[1:4,1:4]+=np.outer(g,g)
    H[4,1:4]=H[1:4,4]=-g
    return H
def positive(k,E,R):
    d=R**2-E**2
    x=-1j*E*g/d
    p=-1j*E+g@x
    N=1+sum((g*R/d)**2)
    u=np.r_[1,x,p,-1j*E*x]/sqrt(2*E*N)
    assert abs(1j*u.conj()@J@u-1)<1e-10
    assert np.linalg.norm(J@H(k,R)@u+1j*E*u)<3e-7
    return u
def quench(k,E):
    u=positive(k,E,r)
    R=r/sqrt(1.3)
    evals,vec=np.linalg.eig(1j*J@H(k,R))
    ind=[i for i in range(8) if evals[i].real>0]
    assert len(ind)==4
    b=[]; a=[]
    for i in ind:
        w=vec[:,i]
        w/=sqrt((1j*w.conj()@J@w).real)
        b.append(abs(u.conj()@J@w.conj())**2)
        a.append(abs(u.conj()@J@w)**2)
    assert abs(sum(a)-sum(b)-1)<1e-9
    # Cross-check by ground-state covariance in canonical coordinates.
    eig,B=np.linalg.eigh(H(k,R))
    hi=(B*eig**(-.5))@B.T
    hs=(B*eig**.5)@B.T
    w,B=np.linalg.eigh(1j*hs@J@hs)
    G=hi@(B*abs(w))@B.conj().T@hi/2
    check=(u.conj()@J@G@J.T@u).real-.5
    assert abs(check-sum(b))<1e-9
    field=(abs(-1j*E*u[0])**2+k*k*abs(u[0])**2)
    mat=(E*E+r*r)*abs(u[1:4])**2
    assert abs(field+sum(mat)-E)<1e-9
    return sum(b),np.r_[field,mat]/E
X=P([0,1])
D=[x*x-X**2 for x in r]
p=(((X-freq)/v)**2-X**2)*D[0]*D[1]*D[2]
for i in range(3):
    p-=X**2*g[i]**2*D[(i+1)%3]*D[(i+2)%3]
roots=p.roots()
print("lab roots",roots)
for x in roots:
    if abs(x.imag)>1e-10: continue
    E=x.real
    k=(E-freq)/v
    N=1+sum((g*r/(r*r-E*E))**2)
    rel=k/E/N-v
    print("E,k,group-v",*("%.8g"%z for z in (E,k,rel)))
    if r[0]<abs(E)<r[1]:
        occ,frac=quench(k,abs(E))
        print("  quench n",occ,"energy fractions",frac)
        # Thermal suppressed occupation at 300 K in the final homogeneous phase.
        print("  thermal n",1/np.expm1(abs(E)/(.00008617333*300)))

# Single material oscillator per cell, after including genuine lattice dispersion.
def lower(k):
    p=2*np.sin(k/2)
    return np.sqrt((p*p+2.-np.sqrt(p**4+4.))/2)
def lattice_H(k,R):
    return np.array([[(2*np.sin(k/2))**2,0,0,0],
                     [0,1+R**2,-1,0],[0,-1,1,0],[0,0,0,1.]],float)
J2=np.block([[np.zeros((2,2)),np.eye(2)],[-np.eye(2),np.zeros((2,2))]])
def basis(k,R):
    e,U=np.linalg.eig(1j*J2@lattice_H(k,R))
    return [U[:,i]/sqrt((1j*U[:,i].conj()@J2@U[:,i]).real)
            for i in np.argsort(e.real) if e[i].real>0]
for target,lo,hi,direction in ((.04,0,.3,1),(.04,pi,2*pi,-1),(-.04,pi,2*pi,-1)):
    for it in range(60):
        k=(lo+hi)/2
        if direction*(lower(k)-.21*k-target)<0: lo=k
        else: hi=k
    E=lower(k)
    gvel=(lower(k+1e-5)-lower(k-1e-5))/2e-5-.21
    assert abs(E-.21*k-target)<1e-12 and direction*gvel>0
    u=basis(k,1.)[0]
    n=sum(abs(u.conj()@J2@w.conj())**2 for w in basis(k,1/sqrt(1.3)))
    print("extended k, Bloch k, E, velocity, n",k,(k+pi)%(2*pi)-pi,E,gvel,n)
