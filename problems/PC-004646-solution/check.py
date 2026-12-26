# SPDX-License-Identifier: Apache-2.0
from itertools import product
import numpy as np
from numpy.linalg import norm,det,eigvalsh
from scipy.optimize import brentq

d0=1.015
gap=.005
limit=.05
core=.80
kw=.1
polar=np.ones(3)/np.sqrt(3)
trans=np.array([1,-1,0])/np.sqrt(2)
ex=(polar+trans)/np.sqrt(2)
ey=(-polar+trans)/np.sqrt(2)
ez=np.cross(ex,ey)
A=(np.ones((3,3))-np.eye(3))@np.array([ex,ey,ez]).T*d0/np.sqrt(2)
vol=abs(det(A))
basis=np.eye(3,dtype=int)
dirs=np.vstack((basis,basis-np.roll(basis,-1,axis=0)))
r0=dirs@A
def move(g):
    r=r0.copy()
    r[:,0]+=g*r[:,1]
    return r

def lengths(g):
    return norm(move(g),axis=1)

yield1=brentq(lambda g:max(abs(lengths(g)-d0))-gap,0,.03)
birth=np.array([brentq(lambda g:lengths(g)[j]-1,0,.14)
                if lengths(.14)[j]<1 else np.inf for j in range(6)])
yield2=min(birth+limit/abs(r0[:,1]))
rest=r0.copy()
for j,g in enumerate(birth):
    if g<np.inf: rest[j]=move(g)[j]
print("basis",A,"cell volume",vol,"volume fraction",np.pi/6/vol)
print("initial yield",yield1,"contacts",birth,"shell yield",yield2)

def bonds(g,weak,shell):
    r=move(g)
    l=lengths(g)
    E=np.zeros(6)
    grad=0*r
    hess=np.zeros((6,3,3))
    if weak:
        for j,(x,b) in enumerate(zip(r,l)):
            n=x/b
            E[j]=kw*(b-d0)**2/2
            grad[j]=kw*(b-d0)*n
            hess[j]=kw*(np.eye(3)-d0/b*(np.eye(3)-np.outer(n,n)))
    if shell:
        for j in np.where(birth<=g)[0]:
            v=r[j]-rest[j]
            E[j]+=v@v/2
            grad[j]+=v
            hess[j]+=np.eye(3)
            assert grad[j]@r[j] <=1e-12
    assert min(l)>core
    stress=grad.T@r/vol
    return E.sum()/vol,stress[0,1],-np.trace(stress)/3,grad,hess

def report(g,weak,shell):
    u,t,p,grad,h=bonds(g,weak,shell)
    nz=np.where(np.trace(h,axis1=1,axis2=2)>0)[0]
    print(f"{g:.9f} {2*len(nz):2d} {u:.10g} {t:.10g} {p:.10g}")

print("gamma, interacting coordination, energy density, shear stress, pressure")
for g in [0,.5*yield1,yield1]: report(g,True,False)
report(yield1,False,False)
for g in sorted(birth[birth<np.inf]): report(g+1e-8,False,True)
report(.10,False,True)
report(yield2,False,True)
report(yield2,False,False)

def simulation(n):
    # Periodic n by n by n cell, no affine displacement constraints.
    ids=np.array(list(product(range(n),repeat=3)))
    edges=(ids[:,None]+dirs[None])%n
    ends=np.ravel_multi_index(edges.transpose(2,0,1),(n,)*3)
    num=len(ids)
    start=np.arange(num)
    shift=(ids[:,None]+dirs[None]-edges)
    for g,weak,shell in [(0,True,False),(yield1,True,False),
                (.02,False,False),(.06,False,True),(.08,False,True),
                (.10,False,True),(yield2,False,False)]:
        u,t,p,grad,h=bonds(g,weak,shell)
        B=move(g)[:3]
        x=ids@B
        restvec=move(g)[None,:,:]
        assert np.max(abs(x[ends]-x[:,None,:]+shift@B-restvec))<2e-14
        forces=np.zeros_like(x)
        dyn=np.zeros((num,3,num,3))
        for j,y in enumerate(ends.T):
            forces[start]+=grad[j]
            forces[y]-=grad[j]
            dyn[start,:,start,:]+=h[j]
            dyn[y,:,y,:]+=h[j]
            dyn[start,:,y,:]-=h[j]
            dyn[y,:,start,:]-=h[j]
        assert norm(forces)<1e-12
        eig=eigvalsh(dyn.reshape(3*num,3*num))
        assert eig[0]>-2e-11
        nzero=sum(eig<2e-10)
        m=sum(birth<=g) if shell else 0
        assert nzero==(3 if weak else 3*n**(3-m))
        if m==3: assert abs(eig[3]-4*np.sin(np.pi/n)**2)<1e-11
        print(n,round(g,6),nzero,round(eig[nzero],9) if nzero<len(eig) else "-")
    # Throughout the pre-yield interval, use bond Hessian variation to
    # bound the gap on the subspace orthogonal to translations.
    k=ids[1:]@dirs.T*2*np.pi/n
    weight=2*(1-np.cos(k))
    minimum=1
    for g in np.linspace(0,yield1,101):
        h=bonds(g,True,False)[-1]
        lk=np.einsum('ij,jab->iab',weight,h)
        minimum=min(minimum,np.min(eigvalsh(lk)))
    safety=24*.4*yield1/200
    print("minimum sampled weak gap, interpolation allowance",minimum,safety)
    assert minimum>safety

print("n, strain, number of null modes, smallest positive eigenvalue")
for n in (4,6,8): simulation(n)
print("contact shear modulus",sum(r0[:3,1]**2)/vol)
assert np.sqrt(2)*d0*(1-.14)>1.1
