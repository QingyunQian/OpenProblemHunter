from rings import *
import sys,time,ctypes as C
from scipy.optimize import minimize
lib=C.CDLL('./cp.so')
lib.obj.argtypes=[C.c_int]*3+[C.c_void_p]*5
lib.obj.restype=C.c_double
def setup(m,n,eta,v,wi):
 t=np.loadtxt(f'r{m}x{n}')
 V=directions(m,t);D=len(V)+1
 U=np.zeros((D,D),complex)
 U[0,0]=wi;U[1,1]=1
 ks=[0,0];z=2
 for i,b in enumerate(t):
  h=m if i<n-1 else m//2
  for j in range(h):
   k=j if i<n-1 else 2*j+1
   ks.append(k)
   U[z+j,z:z+h]=np.exp(-1j*pi*(2*np.arange(h)+i%2)*k/m)/sqrt(h)
  z+=h
 assert np.max(abs(U@U.conj().T-np.identity(D)-np.diag([wi**2-1]+[0]*(D-1))))<1e-10
 x,y,z=(U[:,1:]@V).T
 def f(a,b,c):
  if not a:
   if not b:return wi**2*v*eta**2*z[c]/3
   return wi*v*eta*(2*(x[b]*x[c]+y[b]*y[c])-z[b]*z[c])/3
  return v*(-z[a]*z[b]*z[c]+2/3*(z[a]*(x[b]*x[c]+y[b]*y[c])+z[b]*(x[c]*x[a]+y[c]*y[a])+z[c]*(x[a]*x[b]+y[a]*y[b])))
 conj=np.argmax(abs(U@U.T),axis=1)
 T=[];dat=[]
 for a in range(D):
  for b in range(a,D):
   for c in range(b,D):
    if (ks[a]+ks[b]+ks[c])%m or c==0:continue
    q=tuple(sorted([conj[a],conj[b],conj[c]]))
    if q<(a,b,c):continue
    mult=(1 if a==c else 3 if a==b or b==c else 6)*(1 if q==(a,b,c) else 2)
    T.append((a,b,c));dat.append((f(a,b,c).real,mult))
 F=np.ascontiguousarray(U.view(float).reshape(D,D,2).transpose(0,2,1).reshape(2*D,D))
 return V,F,np.array(T,np.int32),np.array(dat)
def run(m,n,K,eta,v,wi,seed,steps,name,init=None):
 V,F,T,dat=setup(m,n,eta,v,wi);D=len(V)+1
 print('dims',D,K,len(T),eta,v,wi,v*eta**3,flush=True)
 t0=time.time()
 rng=np.random.default_rng(seed)
 X=rng.normal(size=(3,3,K))
 X[0,2]=rng.choice([-1.,1.],K)
 X[1,2]=1;X[2,2]=-X[0,2]
 x0=np.empty((3*(D-1)+1,K))
 x0[0]=0
 x0[1:]=np.tanh(2.2*(V@X)+.4*rng.standard_normal((3,D-1,K))).reshape(-1,K)
 if init:
  x0[:]=np.load(init+'.npy')
 bounds=[(-8.,5.)]*K+[(-1.,1.)]*((D-1)*3*K)
 nc=0
 e=np.empty(len(T))
 def fun(x):
  nonlocal nc
  nc+=1
  y=x.reshape(-1,K)
  xh=np.empty((3,D,K));xh[:,0]=1;xh[:,1:]=y[1:].reshape(3,D-1,K)
  weights=np.exp(y[0]*.5)
  weights/=np.mean(weights)
  w=weights**(1/3)
  xf=(F@xh)*w
  gf=np.empty_like(xf)
  val=lib.obj(D,K,len(T),T.ctypes.data,dat.ctypes.data,xf.ctypes.data,gf.ctypes.data,e.ctypes.data)
  deriv=np.empty_like(y)
  grad=F.T@gf
  deriv[1:]=grad[:,1:].reshape(-1,K)*w
  d=np.einsum('ijk,ijk->k',xf,gf)
  deriv[0]=(d-weights*d.mean())/6
  if nc in [1,5,20,50,100,200] or nc%500==0 or val<1e-8 and nc%50==0:
   print(nc, 'l2',sqrt(val),'max',abs(e).max(),'g',np.linalg.norm(deriv),'sat',np.mean(abs(x)>=1.),'elapsed',time.time()-t0,flush=True)
   if nc>=50:np.save(name+'_best',y)
  return val,deriv.ravel()
 opt=minimize(fun,x0.ravel(),jac=True,method='L-BFGS-B',bounds=bounds,options={'maxiter':steps,'ftol':1e-23,'gtol':1e-15,'maxcor':12,'maxfun':steps*2})
 print(opt.message,opt.nit,fun(opt.x)[0],time.time()-t0)
 np.save(name,opt.x.reshape(-1,K))
if __name__=='__main__':run(*map(int,sys.argv[1:4]),*map(float,sys.argv[4:7]),*map(int,sys.argv[7:9]),*sys.argv[9:])
