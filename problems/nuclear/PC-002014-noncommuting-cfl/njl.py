import numpy as np
from scipy.optimize import root
from math import pi
I=np.eye(9); T=.5; mu=500.
# color-major ru, rd, rs, gu, gd, gs, bu, bd, bs
ep=np.zeros((3,3,3))
for a in range(3):
 b,c=(a+1)%3,(a+2)%3
 ep[a,b,c]=1;ep[a,c,b]=-1
G=np.array([np.kron(A,A) for A in ep])
q=np.array([np.tile([-2.,1.,1.],3)/3,np.repeat([.5,-.5,0],3),np.repeat([1.,1.,-2.],3)/3])
sy=np.diag([1]*9+[-1]*9)
s=mu**2/(2*pi**2)
def grid(h):
 global p,w,K
 z,a=np.polynomial.legendre.leggauss(8)
 intervals=[(0,360,8),(360,580,h),(580,800,8)]
 u=[];v=[]
 for l,r,n in intervals:
    dx=(r-l)/n
    u.extend((l+dx*(np.arange(n)[:,None]+(z+1)/2)).ravel())
    v.extend(np.tile(a*dx/2,n))
 p=np.array(u)
 w=np.array(v)*p**2/(2*pi**2)
 K=0.
 K=-grad([25.,25.,25.,0,0,0],0.,0.)[0]*s/25
def basis(x,m):
 D=np.einsum('i,ijk->jk',x[:3],G)
 nu=mu+np.array(x[3:])@q-np.tile([0,0,m/2],3)
 return np.block([[-np.diag(nu),D],[D,np.diag(nu)]])
def grad(x,m,t=T):
 E,V=np.linalg.eigh(basis(x,m)+np.r_[p,-p][:,None,None]*sy)
 y=np.tanh(E/(2*t)) if t else np.sign(E)
 M=np.einsum('ki,kji,kli->jl',-.5*np.r_[w,w][:,None]*y,V,V,optimize=True)
 g=np.r_[K*np.array(x[:3])+2*np.einsum('ij,kij->k',M[:9,9:],G),q@(M[9:,9:]-M[:9,:9]).diagonal()]
 g[3]-=x[3]**3/(3*pi*pi)+x[3]*t*t/3
 return g/s
def mass(x,m):
 E,V=np.linalg.eigh(basis(x,m)+np.r_[p,-p][:,None,None]*sy)
 E=E.reshape(2,-1,18);V=V.reshape(2,-1,18,18)
 X=np.kron(np.array([[0,.5,0],[.5,0,0],[0,0,0]]),np.eye(3))
 J=np.kron(np.eye(2),X)
 c=800**2/(2*pi*pi)
 for a in range(2):
    for b in range(2):
        A=E[a,:,:,None];B=E[b,:,None,:]
        d=A-B
        t=np.tanh(A/(2*T))
        y=(t-np.tanh(B/(2*T)))/np.where(abs(d)>1.e-7,d,1)
        y=np.where(abs(d)>1.e-7,y,(1-t*t)/(2*T))
        H=V[a].transpose(0,2,1)@J@V[b]
        c-=.5*(1 if a==b else 2)/3*np.einsum('i,ijk,ijk,ijk',w,H,H,y)
 return c/s
