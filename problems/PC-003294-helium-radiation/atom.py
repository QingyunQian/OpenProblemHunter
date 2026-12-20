# SPDX-License-Identifier: Apache-2.0
"""Explicitly correlated two-electron singlet S and P_z basis. Atomic units."""
from functools import lru_cache
from math import factorial
from itertools import product
import numpy as np
from scipy.constants import physical_constants as pc
from scipy.linalg import eigh

@lru_cache(None)
def term(a,b,i,j,k,t):
    # t factors from the generating function, extracting the ordinary coefficient.
    if min(i,j,k)<0:
        return 0.
    if t==0:
        return float(i+j+k==0)
    prev=term(a,b,i,j,k,t-1)
    if t!=1:
        prev+=term(a,b,i-1,j,k,t)
    if t!=2:
        prev+=term(a,b,i,j-1,k,t)
    if t!=3:
        prev+=term(a,b,i,j,k-1,t)
    return prev/(b if t==1 else a if t==2 else a+b)

@lru_cache(None)
def integral(a,b,i,j,k):
    assert min(i,j,k)>=-1
    # Overall factor 16 pi^2 dropped from every matrix.
    return term(a,b,i+1,j+1,k+1,3)*factorial(i+1)*factorial(j+1)*factorial(k+1)

def expand(key,op):
    # Each monomial has one scalar or Cartesian angular factor.
    a,b,i,j,k,q=key
    terms=[]
    def add(c,u=0,v=0,w=0,l=q):
        if c:
            terms.append((c,u,v,w,l))
    if op=="I":
        add(1.)
    elif op=="H":
        # Coulomb potential and all unmixed derivatives.
        add(-2.,-1)
        add(-2.,0,-1)
        add(1.,0,0,-1)
        add(-.5*(a*a+b*b))
        add(-.5*i*(i+1),-2)
        add(-.5*j*(j+1),0,-2)
        add(a*(i+1),-1)
        add(b*(j+1),0,-1)
        add(-k*(k+1),0,0,-2)
        # Mixed derivatives r-u and s-u.
        for f,x,y,z in [(1.,2,0,0),(-1.,0,2,0),(1.,0,0,2)]:
            add(-.5*f*i*k,x-2,y,z-2)
            add(.5*f*a*k,x-1,y,z-2)
            add(-.5*f*j*k,y,x-2,z-2)
            add(.5*f*b*k,y,x-1,z-2)
        if q:
            if q==1:
                add(-i,-2)
                add(a,-1)
            else:
                add(-j,0,-2)
                add(b,0,-1)
            add(-k,0,0,-2)
            add(k,0,0,-2,3-q)
    elif op=="z":
        assert q==0
        add(1.,l=1)
        add(1.,l=2)
    elif op=="grad":
        assert q==0
        # (d/dz1+d/dz2) kills every factor of u.
        add(i,-2,l=1)
        add(-a,-1,l=1)
        add(j,0,-2,l=2)
        add(-b,0,-1,l=2)
    return terms

def symmetry(m,p):
    keys=[]
    for a,b in [(1.75,1.75),(.55,2.)]:
        for i,j,k in product(range(m+1),repeat=3):
            if i+j+k>m or (not p and a==b and i>j):
                continue
            keys.append(((a,b,i,j,k,p),(b,a,j,i,k,2*p)))
    return keys

def block(left,right,op):
    value=np.zeros((len(left),len(right)))
    for jj,(ket,_) in enumerate(right):
        a,b,i,j,k,q=ket
        components=expand(ket,op)
        # The second ket follows by exchange because the bra is symmetrized.
        for ii,bras in enumerate(left):
            v=0.
            for A,B,I,J,K,Q in bras:
                R,S,U=i+I,j+J,k+K
                for f,x,y,z,l in components:
                    r,s,u=R+x,S+y,U+z
                    if not Q and not l:
                        w=integral(a+A,b+B,r,s,u)
                    elif Q==l==1:
                        w=integral(a+A,b+B,r+2,s,u)/3
                    elif Q==l==2:
                        w=integral(a+A,b+B,r,s+2,u)/3
                    else:
                        assert Q*l
                        w=(integral(a+A,b+B,r+2,s,u)+integral(a+A,b+B,r,s+2,u)
                           -integral(a+A,b+B,r,s,u+2))/6
                    v+=f*w
            value[ii,jj]=2*v
    return value

def sector(m,p):
    basis=symmetry(m,p)
    H=block(basis,basis,"H")
    S=block(basis,basis,"I")
    d=1./np.sqrt(np.diag(S))
    h=H*d[:,None]*d
    s=S*d[:,None]*d
    assert np.max(abs(h-h.T))<2.e-9
    vals,vec=eigh((s+s.T)/2)
    keep=vals>1.e-11*vals[-1]
    W=vec[:,keep]/np.sqrt(vals[keep])
    G=W.T@((h+h.T)/2)@W
    E,V=eigh((G+G.T)/2)
    U=d[:,None]*(W@V[:,:2])
    assert np.max(abs(U.T@S@U-np.eye(2)))<1.e-6
    return basis,E[:2],U,int(sum(keep))

def atom(m,verbose=True):
    s,Es,S,ns=sector(m,0)
    p,Ep,P,np_=sector(m,1)
    energy=Ep[0]-Es
    mu=P[:,0]@block(p,s,"z")@S
    der=P[:,0]@block(p,s,"grad")@S
    v=-der/energy
    err=abs(v/mu-1)
    fine=pc["fine-structure constant"][0]
    tau=pc["atomic unit of time"][0]
    A=(4./3)*fine**3*energy**3*mu**2/tau
    if verbose:
        print("order",m,"S",len(s),ns,"P",len(p),np_)
        print("energies","%.11f %.11f %.11f"%(*Es,Ep[0]))
        print("dipoles %.9f %.9f velocity discrepancy %.5g %.5g"%(*abs(mu),*err))
        print("rates %.9g %.9g"%(A[0],A[1]),flush=True)
    return energy,abs(mu),A,err
if __name__=="__main__":
    for m in range(2,7):
        atom(m)
