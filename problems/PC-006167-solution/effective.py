# SPDX-License-Identifier: Apache-2.0
"""Galerkin check of the 1/N spectral coefficients in spectrum.md. kappa=1, omega0=2."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import sph_harm_y
from scipy.linalg import eig
from scipy import sparse as sp
from math import pi

X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.])
pauli=np.stack([X,Y,Z])

def orbit(g):
 def rhs(t,u):
  h=(-2j*X-(1+1j*g*np.sin(3*t))*Z)/2
  return (h @ u.reshape(2,2)).ravel()
 a=solve_ivp(rhs,(0.,2*pi/3),np.eye(2,dtype=complex).ravel(),
              rtol=2e-13,atol=2e-14,dense_output=True,method='DOP853')
 assert a.success
 return a.sol

def coefficients(nu,m):
 # Use F = V diag(exp(-i*pi*nu),exp(i*pi*nu)) inv(V).
 T=2*pi/3
 def target(g):
  return np.trace(orbit(g)(T).reshape(2,2)).real/2-np.cos(pi*nu)
 g=brentq(target,1.,3.,xtol=1e-13)
 U=orbit(g)
 lam,V=np.linalg.eig(U(T).reshape(2,2))
 ids=np.argsort(lam.imag)
 V=V[:,ids]
 assert max(abs(lam[ids]-np.exp(np.array([-1j,1j])*pi*nu)))<1e-10
 # Adjoint action on the real rotation/gradient basis.
 def vec(A,B):
  H=np.linalg.solve(A,B @ A)
  v=np.trace(pauli @ H,axis1=1,axis2=2)
  return np.r_[-v.imag,v.real]
 C=np.zeros((6,6))
 b=np.zeros(6)
 nodes,weights=np.polynomial.legendre.leggauss(m)
 for t,w in zip((nodes+1)*T/2,weights*T/2):
  A=U(t).reshape(2,2) @ V
  for P in (X,Y):
   a=vec(A,-.5j*P)
   C+=w*np.outer(a,a)
  b-=w*vec(A,.5*Z)
 return g,V,C,b

def generators(p):
 basis=[(l,m) for l in range(p+1) for m in range(-l,l+1)]
 n=len(basis)
 idx={k:j for j,k in enumerate(basis)}
 plus=sp.lil_matrix((n,n),dtype=complex)
 dz=sp.lil_matrix((n,n),dtype=complex)
 def a(l,m):
  return np.sqrt((l*l-m*m)/(4*l*l-1.))
 for j,(l,m) in enumerate(basis):
  if m<l:plus[idx[l,m+1],j]=np.sqrt((l-m)*(l+m+1))
  if l<p:dz[idx[l+1,m],j]=-l*a(l+1,m)
  if l>abs(m):dz[idx[l-1,m],j]=(l+1)*a(l,m)
 plus=plus.tocsr()
 dz=dz.tocsr()
 xx=.5j*(plus+plus.T)
 xy=.5*(plus-plus.T)
 xz=sp.diags([1j*m for l,m in basis],format='csr')
 dy=xx@dz-dz@xx
 dx=dz@xy-xy@dz
 return basis,[xx,xy,xz,dx,dy,dz]

def spin_weights(V,basis,rgt,left):
 # Orthogonally project n(Vu) into the selected harmonics, then evaluate
 # the Riesz component at the inverse image of the south pole.
 a,b=np.linalg.solve(V,np.array([0.,1.]))
 theta=2*np.arctan2(abs(b),abs(a))
 phi=np.angle(b)-np.angle(a)
 points=72
 z,w=np.polynomial.legendre.leggauss(points)
 v=2*pi*np.arange(2*points)/(2*points)
 U=np.array([np.sqrt((1+z[:,None])/2)+np.zeros_like(v),np.sqrt((1-z[:,None])/2)*np.exp(1j*v)])
 A,B=V @ U.reshape(2,-1)
 n=np.column_stack([2*(A.conj()*B).real,2*(A.conj()*B).imag,abs(A)**2-abs(B)**2])
 n/=np.linalg.norm(n,axis=1)[:,None]
 n=n.reshape(len(z),len(v),3)
 n=np.fft.fft(n,axis=1)*2*pi/len(v)
 pos=np.array([sph_harm_y(l,m,theta,phi) for l,m in basis])
 obs=np.array([(w*sph_harm_y(l,m,np.arccos(z),0.).conj())@n[:,m,:] for l,m in basis])
 return np.linalg.norm((pos @ rgt)*(left.conj() @ obs)/np.vdot(left,rgt))

def calc(nu,V,C,b,L):
 # Leave one extra harmonic before multiplying two generators.
 basis,Ys=generators(L+1)
 H=sum(b[i]*u+sum(C[i,j]*(u@v) for j,v in enumerate(Ys)) for i,u in enumerate(Ys))
 use=np.array([k for k,(l,m) in enumerate(basis) if l<=L and
               (m%2==1 if nu==.5 else m==1)])
 full=H
 H=H[use,:][:,use].toarray()
 lam,le,ri=eig(H,left=True,right=True)
 k=np.argmax(lam.real)
 val=lam[k]
 if nu==.5 and val.imag>0:k=np.argmin(abs(lam-val.conjugate()))
 weight=spin_weights(V,[basis[j] for j in use],ri[:,k],le[:,k])
 assert abs(lam[k].real-max(lam.real))<1e-9
 # Compression to each return character is group averaging.
 sectors=range(2) if nu==.5 else range(-L,L+1)
 gap=1.e8
 for block in sectors:
  ix=np.array([j for j,(l,m) in enumerate(basis) if l<=L and (m%2==block if nu==.5 else m==block)],dtype=int)
  assert len(ix)
  ev=np.linalg.eigvals(full[ix,:][:,ix].toarray())
  if block==0:
   assert min(abs(ev))<1.e-9
   ev=np.delete(ev,np.argmin(abs(ev)))
  if len(ev):gap=min(gap,-ev.real.max())
 assert gap>1.e-6
 return np.array([lam[k].real,lam[k].imag,weight,gap])

def run():
 print('Effective generator | g, harmonic cutoff, real z, imaginary z, south-pole spin weight, global decay')
 for nu in (.5,1/np.sqrt(5.)):
  vals=[]
  for m,L in [(32,8),(56,16),(88,24)]:
   g,V,C,b=coefficients(nu,m)
   x=calc(nu,V,C,b,L)
   print('%.9f %2d %+.7f %+.7f %.7f %.7f'%(g,L,*x))
   vals.append(x)
  assert np.max(abs(vals[-2]-vals[-1]))<1e-5
if __name__=='__main__':run()
