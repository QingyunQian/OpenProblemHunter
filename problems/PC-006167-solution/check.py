# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def flow(g,om,w=2.):
 def rhs(s,Y):
  a=-(1.+1j*g*np.sin(s))/(2*om)
  b=-.5j*w/om
  return np.array([a*Y[0]+b*Y[2],a*Y[1]+b*Y[3],b*Y[0]-a*Y[2],b*Y[1]-a*Y[3]])
 U=solve_ivp(rhs,(0.,np.pi),np.eye(2,dtype=complex).ravel(),atol=1.e-13,rtol=5.e-13,method='DOP853').y[:,-1].reshape(2,2)
 Z=np.diag([1.,-1.])
 R=Z @ U.conj() @ Z @ U
 assert abs(np.linalg.det(R)-1)<1.e-8 and abs(np.trace(R).imag)<1e-9
 return R
def tau(g,o):return np.trace(flow(g,o)).real/2
from scipy import sparse as sp, linalg as la
def prep(n):
 d=n+1
 s=n/2
 k=np.arange(1,d)
 L=sp.diags(np.sqrt(k*(d-k)),-1,shape=(d,d),format='csr')
 Z=sp.diags(s-np.arange(d))
 X=(L.T+L)/2.
 A=L.T @ L
 I=sp.eye(d)
 def lr(B):return sp.kron(B,I)+sp.kron(I,B.T)
 def comm(B):return -1j*(sp.kron(B,I)-sp.kron(I,B.T))
 C=2.*comm(X)+(sp.kron(L,L)-.5*lr(A))/s
 D=comm(Z)
 # Orthonormal Hermitian basis for row-major matrix vectorization
 rows=[];cols=[];vals=[];signs=[]
 def add(v,sign):
  for t,y in v:
   rows.append(t);cols.append(len(signs));vals.append(y)
  signs.append(sign)
 for i in range(d):add([(i*d+i,1.)],1)
 h=1/np.sqrt(2)
 for i in range(d):
  for j in range(i):
   a,b=i*d+j,j*d+i
   add([(a,h),(b,h)],(-1)**(i-j))
   add([(a,1j*h),(b,-1j*h)],-(-1)**(i-j))
 P=sp.csc_matrix((vals,(rows,cols)),shape=(d*d,d*d))
 def transform(U):
  V=(P.T.conj() @ U @ P).tocsr()
  assert np.max(np.abs(V.data.imag))<1e-12
  return V.real.copy()
 ops=np.array([(P.T.conj() @ B.toarray().ravel()).real
               for B in (X,(L.T-L)/(2j),Z)])/s
 return transform(C),transform(D),np.array(signs),ops,P
def channel(n,g,om,tol=2e-9,full=False):
 C,D,signs,ops,P=prep(n)
 dim=len(signs)
 def fun(t,Y):
  V=Y.reshape(dim,-1)
  return (C @ V+(g*np.sin(om*t))*(D @ V)).ravel()
 r=solve_ivp(fun,(0,(2 if full else 1)*np.pi/om),np.eye(dim).ravel(),
             method='DOP853',atol=tol*1e-3,rtol=tol,t_eval=[(2 if full else 1)*np.pi/om])
 assert r.success
 F=r.y[:,-1].reshape(dim,dim)
 if not full:F*=signs[:,None]
 assert np.max(abs(F[:n+1].sum(axis=0)-np.r_[np.ones(n+1),np.zeros(dim-n-1)]))<5.e-8
 return F,ops,P

def modes(n,g,om,ty,tol=2e-9):
 F,ops,P=channel(n,g,om,tol)
 dim=len(F)
 if n<=6:
  full=channel(n,g,om,tol/20,True)[0]
  phi=F @ F
  assert np.max(abs(phi-full))<2e-7
  d=n+1
  choi=(P @ phi) @ P.T.conj().toarray()
  choi=choi.reshape(d,d,d,d).transpose(0,2,1,3).reshape(dim,dim)
  assert np.linalg.eigvalsh(choi).min()>-1.e-7
 ev,U,V=la.eig(F,left=True,right=True)
 idx=np.argsort(-abs(ev))
 assert abs(ev[idx[0]]-1)<2.e-8
 r0=np.zeros(dim);r0[n]=1. # south pole
 data=[]
 for j in idx[1:]:
  if ev[j].imag < -1.e-8:continue
  lam=ev[j]**2
  res=(ops @ V[:,j])*((U[:,j].conj() @ r0)/(U[:,j].conj() @ V[:,j]))
  amp=np.linalg.norm(res)
  if amp<1.e-7:continue
  data.append([abs(lam),abs(np.angle(lam))/(2*np.pi),amp,np.linalg.norm(F @ V[:,j]-ev[j]*V[:,j])])
  if len(data)>=5:break
 return np.array(data)

def parameters():
 om=3.
 def root(t):
  return brentq(lambda g:tau(g,om)-t,1.,3.,xtol=2.e-14)
 return om,[("double",root(0.)),("irr",root(np.cos(np.pi/np.sqrt(5)))),("locked",6.)]
from scipy.sparse.linalg import LinearOperator,eigs

def arnoldi(n,g,om,ty,tol=3.e-9):
 C,D,s,ops,_=prep(n)
 CT=C.T.tocsr();DT=D.T.tocsr()
 dim=len(s)
 def apply(x,left=False,tight=1.):
  A,B=(CT,DT) if left else (C,D)
  y=s*x if left else x
  def rhs(t,v):return A @ v+g*np.sin(om*t)*(B @ v)
  t1=np.pi/om
  p=solve_ivp(rhs,(0.,t1),y,method='DOP853',atol=tol*tight*1.e-4,
              rtol=tol*tight,t_eval=[t1])
  assert p.success
  return p.y[:,0] if left else s*p.y[:,0]
 def eigen(left):
  v0=np.random.default_rng(7000+n+int(left)).normal(size=dim)
  op=LinearOperator((dim,dim),matvec=lambda v:apply(v,left),dtype=float)
  return eigs(op,which='LM',k=6,ncv=18,tol=2.e-8,v0=v0)
 ev,V=eigen(False)
 el,U=eigen(True)
 idx=np.argsort(-abs(ev))
 assert abs(ev[idx[0]]-1)<2.e-7
 data=[]
 for j in idx[1:]:
  if ev[j].imag < -1.e-8:continue
  z=ev[j]
  omega=abs(np.angle(z*z))/(2*np.pi)
  if ty!='locked' and omega<.35:continue
  a=V[:,j]
  h=np.argmin(abs(el-z.conjugate()))
  b=U[:,h]
  err=abs(el[h]-z.conjugate())
  assert err<3e-6
  res=(ops @ a)*(b[n].conjugate()/(b.conj() @ a))
  er=max(np.linalg.norm(apply(a,False,.2)-z*a),
         np.linalg.norm(apply(b,True,.2)-z.conjugate()*b))
  amp=np.linalg.norm(res)
  assert er<3.e-6
  if amp>1e-3:return np.array([abs(z)**2,omega,amp,er,err,abs(ev[idx[1]])**2])
 raise ArithmeticError(ev)
def enclosure():
 # A finite outward-rounded quadratic midpoint product and an analytic O(1/m) allowance.
 from mpmath import iv
 iv.dps=28
 one=iv.mpc(1)
 i=iv.mpc(0,1)
 m=1024
 T=2*iv.pi/3
 h=T/m
 a,d=one,one
 b,c=iv.mpc(0),iv.mpc(0)
 for j in range(m):
  u=-.5-3*i*iv.sin(3*h*(j+.5))
  # generator = [[u,-i],[-i,-u]]
  z=1+.5*h*h*(u*u-1)
  r=z+h*u
  s=z-h*u
  v=-i*h
  a,b,c,d=r*a+v*c,r*b+v*d,v*a+s*c,v*b+s*d
 t=((a+d)/2).real
 B=iv.mpf('4.5')
 rho=iv.exp(B*h)*(B*h)**3/6
 eps=iv.exp(T/2)*18*T*T/(8*m)+iv.exp(T/2+m*rho)*m*rho
 print("polynomial product half trace",t,"error bound",eps)
 assert t.a-eps.b>1

if __name__=="__main__":
 enclosure()
 om,params=parameters()
 for ty,g in params:
  x=tau(g,om)
  print("%s g=%.10f half-trace=%.10f"%(ty,g,x))
  if x>1:print("predicted locked factor %.8f"%np.exp(-2*np.arccosh(x)))
  else:print("rotation (cycles) %.8f"%(np.arccos(x)/np.pi))
 for g in [1.,2.,4.,6.]:
  print("half-traces at Omega=1,2,3,4,5",g," ".join("%.5f"%tau(g,o) for o in (1.,2.,3.,4.,5.)))
 print("N, condition, modulus, cycles, residue norm (oscillatory only), largest subunit modulus")
 for n in (4,8,16,32,64,96):
  for ty,g in params:
   if n==4:
    r=modes(n,g,om,ty)
    val=r[0] if ty=="locked" else r[1]
    e=np.r_[val[:3],val[3],0.,r[0,0]]
   else:
    e=arnoldi(n,g,om,ty)
    if n==8:
     r=modes(n,g,om,ty,tol=4.e-10)
     val=r[0] if ty=="locked" else r[1]
     np.testing.assert_allclose(e[:3],val[:3],atol=2.e-6)
   assert e[2]>.05 and e[3]<1.e-6 and e[4]<1.e-6
   assert e[0]<1. and e[5]<1.
   print(n,ty,"%.6f %.6f"%(e[0],e[1]),"%.5f"%e[2] if ty!="locked" else "-","%.6f"%e[-1],flush=True)
 import sys
 from pathlib import Path
 sys.path.insert(0,str(Path(__file__).resolve().parent))
 import symbols,effective
 symbols.run()
 effective.run()
