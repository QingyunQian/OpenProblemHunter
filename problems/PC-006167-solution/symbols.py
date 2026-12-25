# SPDX-License-Identifier: Apache-2.0
"""Test both exact generator formulas on a basis of observables."""
from math import comb,pi
from scipy.special import sph_harm_y
from pathlib import Path
import numpy as np
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from effective import generators

def matrices(p):
 basis,(x,y,z,dx,dy,dz)=generators(p)
 n=len(basis)
 ind={k:i for i,k in enumerate(basis)}
 h=np.zeros((n,n))
 for i,(l,m) in enumerate(basis):
  if l>abs(m):
   t=np.sqrt((l*l-m*m)/(4*l*l-1))
   j=ind[l-1,m]
   h[i,j]=h[j,i]=t
 delta=np.diag([-l*(l+1.) for l,m in basis])
 k=1.32
 V=(2.1*x-.67*z-k*dz).toarray()
 A=-V-2*k*h
 R=k*(x@x+y@y-dz).toarray()
 Z=R-k*h@delta
 D=k*((x@x+y@y+3*dz).toarray()+h@delta-4*h)
 sl=slice(0,p*p)
 E=Z+.5*(delta@V-V@delta)
 G=D+.5*(delta@A-A@delta)
 assert np.max(abs((E-R)[:,sl]))<1e-11
 assert np.max(abs((G-R.T.conj())[:,sl]))<1e-11
 return basis,V,Z,A,D,k

def run():
 p=6
 basis,V,Z,A,D,k=matrices(p)
 u,w=np.polynomial.legendre.leggauss(40)
 phi=2*pi*np.arange(72)/72
 funcs=np.array([sph_harm_y(l,m,np.arccos(u[:,None]),phi) for l,m in basis])
 F=(funcs*w[None,:,None]/(2*len(phi))).reshape(len(basis),-1)
 for N in [6,12,24]:
  d=N+1
  psi=np.array([np.sqrt(float(comb(N,r)))*((1+u[:,None])/2)**((N-r)/2)*
                ((1-u[:,None])/2)**(r/2)*np.exp(1j*r*phi) for r in range(d)]).reshape(d,-1)
  Q=d*F@(psi[:,None,:]*psi[None,:,:].conj()).reshape(d*d,-1).T
  assert np.max(abs(Q[0].reshape(d,d)*np.sqrt(4*pi)-np.eye(d)))<1e-11
  r=np.arange(1,d)
  J=np.diag(np.sqrt(r*(d-r)),-1)
  H=2.1*(J.T+J)/2-.67*np.diag(N/2-np.arange(d))
  W=J.T@J
  for sign,B,C in [(1,V,Z),(-1,A,D)]:
   L=J if sign<0 else J.T
   q=Q[:p*p].reshape(-1,d,d)
   actual=sign*1j*(H@q-q@H)+(2*k/N)*(L@q@L.T-(W@q+q@W)/2)
   pred=(B+C/N)[:,:p*p].T@Q
   assert np.max(abs(actual.reshape(p*p,-1)-pred))<1e-10
 print('Forward and backward symbol identities on 36 harmonics, N=6,12,24, errors < 1e-10')

if __name__=='__main__':run()
