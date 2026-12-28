# SPDX-License-Identifier: Apache-2.0
"""Dressed Walsh fixed-point quasimodes summed to exact eigenstates."""
import numpy as np
from numpy.linalg import norm
from functools import reduce

F=1j**np.outer(np.arange(4),np.arange(4))/2
H=np.array([[1,1],[1,-1]])/np.sqrt(2)
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
d=np.array([1.,0.,0.,0.])
u=np.ones(4)/2


def dress(x):
    y=x.copy()
    y[1::2]=x[1::2,...,::-1]
    return y


def shift(x,g):
    return np.moveaxis(np.tensordot(g,x,axes=1),0,-2)


def step(x):
    return dress(shift(dress(x),F))


def relay(x):
    return shift(x,np.eye(4))@H


def rotor(x):
    y=np.empty_like(x)
    for i in range(4):
        y[(i+1)%4]=x[i]@([X,H,Z,H][i])
    return y


def scar(k):
    y=sum(reduce(np.kron,[a]*(k-j)+[b]*j) for a,b in [(d,u),(u,d)] for j in range(k))
    return dress(np.kron(y/norm(y),[1.,0.]).reshape((4,)*k+(2,))).astype(complex)


def test(U,y):
    def hit(x):
        return norm(U(x)[...,0,:])**2
    z=hit(y)
    mask=np.eye(4).reshape((4,4)+(1,)*(y.ndim-1))
    incoherent=sum(hit(q*y) for q in mask)
    perturb=y.copy()
    perturb[0]*=-1
    return z,incoherent,z-hit(perturb)


for k in [3,4,5,6,7,8]:
    y=scar(k)
    assert norm(step(y)-y)<1e-11
    z,b,r=test(step,y)
    assert abs(b-.25)<1e-10
    assert z>b
    bare=test(lambda x:shift(x,F),y)[0]
    assert z-bare>.05
    for U in [relay,rotor]:
        p,q,s=test(U,y)
        assert abs(p-q)+abs(s)<1e-10
    # First position symbol and first reversed momentum symbol both zero.
    joint=norm(np.tensordot(u,y[0],axes=(0,-2)))**2
    rho=y.reshape(-1,2).conj().T@y.reshape(-1,2)
    print(k,*(f"{x:.7f}" for x in [joint,z,b,bare,r,np.trace(rho@rho).real]))
localized=reduce(np.kron,[d]*3+[np.array([1.,0.])]).reshape(4,4,4,2).astype(complex)
assert max(abs(test(step,localized)[2]),abs(test(rotor,localized)[2]))<1e-10
for j in range(4):
    assert abs(norm(localized[j])-1)<1e-10
    localized=rotor(localized)
print("regular four-step population cycle and zero relabel contrasts passed")
