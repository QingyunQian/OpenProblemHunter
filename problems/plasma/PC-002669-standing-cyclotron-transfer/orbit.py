import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import root
P=.01
K=.525
w=.2665
T=2*np.pi/w
vr=(1-w)/K
def gl(a,b,n):
    x,y=roots_legendre(n)
    return (a+b+(b-a)*x)/2, (b-a)*y/2
def geom(h,o):
    c=np.cos(o*h)
    s=np.sin(o*h)
    a=np.ones_like(h)
    z=h*0
    R=np.array([[c,s,z],[-s,c,z],[z,z,a]]).transpose(2,0,1)
    D=np.array([P*s/o,P*(c-1)/o,K*h]).T
    return R,D
def field(n):
    k=np.array([P,0,K])
    def block(o,n):
        r=abs(o)
        t,q=gl(0,24/K/np.sqrt(r),n)
        R,D=geom(t,o)
        V=(np.eye(3)-.5*r*D[:,:,None]*D[:,None,:])@R
        return t,V*(q*r*np.exp(-.25*r*(D**2).sum(axis=1)))[:,None,None]
    blocks=[block(1,n),block(-1836,10*n)]
    def matrix(u):
        f=complex(*u)
        return np.outer(k,k)+((1e-4*f)**2-k@k)*np.eye(3)+1j*f*sum(np.einsum('i,ijk->jk',np.exp(1j*f*t),V) for t,V in blocks)
    sol=root(lambda u:(np.linalg.det(matrix(u)).real,np.linalg.det(matrix(u)).imag),[w,-.04],tol=2e-10)
    M=matrix(sol.x)
    vec=np.linalg.svd(M)[-1][-1].conj()
    assert np.linalg.norm(M@vec)<1e-8
    print('eigenfrequency, residual, E',sol.x,np.linalg.norm(M@vec),vec/vec[0])
    return vec/vec[0],complex(*sol.x)
def clock(s,m):
    # t in [0,2T], taper starts at t-s = -4T, ends at -3T
    def I(a,b,p):
        return (b-a)*np.exp(1j*p*w*(a+b)/4)*np.sinc(p*(b-a)/(2*T))
    a=np.clip(s-4*T,0,2*T)
    b=np.clip(s-3*T,0,2*T)
    return (I(b,2*T,m)+.5*I(a,b,m)-.25*(np.exp(-.5j*w*s)*I(a,b,m+1)+np.exp(.5j*w*s)*I(a,b,m-1)))/(2*T)
def response(v,E,n=120):
    h,q=np.hstack([gl(i*T,j*T,n) for i,j in ((0,3),(3,4),(4,5),(5,6))])
    R,D=geom(h,1)
    L=D[:,:2]
    F=q*np.exp(1j*w*h-(L**2).sum(axis=1)/4)
    Y=R@E
    U=(np.eye(2)-.5*L[:,:,None]*L[:,None,:])@Y[:,:2,None]
    V=-1j*L*E[2]
    A=.5*F[:,None]*(clock(h,0)[:,None]*E[:2].conj()+np.exp(.2j*P)*clock(h,-4)[:,None]*E[:2])
    B=np.exp(-1j*K*v[:,None]*h)
    return B@(U[:,:,0]*A).sum(axis=1)+v*(B@(V*A).sum(axis=1))

SRC=r'''#include <cmath>
#include <complex>
using namespace std;
using C=complex<double>;
constexpr double K=.525,P=.01,om=.2665,T=2*M_PI/om;
extern "C" double work(double u,double z0,double eps,int n,int nt,int ng,int ns,const double* r,const double* wt,const double* e) {
 C Ey(e[0],e[1]),Ez(e[2],e[3]),f(e[4],e[5]),Bx=-e[6]*K*Ey/f,By=e[6]*(K-P*Ez)/f,Bz=e[6]*P*Ey/f;
 double ans=0;
 for(int it=0;it<nt;++it){
   double tf=T*2*it/nt,dt=-(tf+4*T)/(ns*4+ns*2*it/nt),c=cos(dt),s=sin(dt),h=dt*.5,a=cos(h),b=sin(h);
   C ph=polar(2*eps*cos(K*z0),P*.1-om*tf);
   for(int ir=0;ir<n;ir++)for(int ia=0;ia<ng;ia++){
      double angle=(ia+.5)*2*M_PI/ng,U=r[ir]*cos(angle),V=r[ir]*sin(angle),x=.1+b*U+(1-a)*V,z=z0+h*u,X=a*U+b*V,Y=a*V-b*U,Z=u;
      for(int i=0;i<ns*4+ns*2*it/nt;i++){
        double t=tf+(i+.5)*dt;
        double R=t < -3*T ? pow(sin(om*t/4),2):1;
        C A=(2*h*eps*R)*polar(1.,P*x-om*t);
        C Q=A*cos(K*z),D=C(0,1)*A*sin(K*z);
        double ex=Q.real(),ey=(Q*Ey).real(),ez=(D*Ez).real(),bx=(D*Bx).real(),by=(D*By).real(),bz=(Q*Bz).real();
        X+=ex;Y+=ey;Z+=ez;
        double d=2/(1+bx*bx+by*by+bz*bz),L=X+Y*bz-Z*by,M=Y+Z*bx-X*bz,N=Z+X*by-Y*bx;
        X+=ex+d*(M*bz-N*by);Y+=ey+d*(N*bx-L*bz);Z+=ez+d*(L*by-M*bx);
        x+=s*X+(1-c)*Y;z+=dt*Z;
        double old=X;X=c*X+s*Y;Y=c*Y-s*old;
      }
      ans+=wt[ir]*r[ir]*(U*ph.real()+V*(ph*Ey).real())*(exp(-(X*X+Y*Y+Z*Z))-exp(-(u*u+r[ir]*r[ir])));
   }
 }
 return ans*2/(ng*nt*eps*eps);
}'''
import ctypes as ct
import tempfile
import subprocess

E,nu=field(360)
pos=(-2.9,-1.4,.1,1.6)
def lin(x):
    v=np.asarray(x)
    a,b=[response(u,E,160)*np.exp(-v*v) for u in (-v,v)]
    return np.stack([(1+np.cos(2*K*z))*(a+b).real+s*np.sin(2*K*z)*(a-b).imag for z in pos for s in (-1,1)],axis=1)
with tempfile.TemporaryDirectory() as d:
    path=d+'/lib.so'
    subprocess.run(['g++','-x','c++','-std=c++17','-O3','-fPIC','-shared','-o',path,'-'],input=SRC,text=True,check=True)
    job=ct.CDLL(path).work
    job.argtypes=[ct.c_double]*3+[ct.c_int]*4+[np.ctypeslib.ndpointer(dtype=np.float64)]*3
    job.restype=ct.c_double
    def prof(x,eps,n,nt,ng,ns,f=w):
        e=np.array([E[1],E[2],complex(f),1.]).view(float)
        r,wt=gl(0,4,n)
        return np.array([[job(sign*u,z,eps,n,nt,ng,ns,r,wt,e) for z in pos for sign in (-1,1)] for u in x])
    np.set_printoptions(precision=5,linewidth=160)
    x=np.array([1.2,1.3,4/3,1.35,1.375,vr,1.425,1.45,1.5,1.6])
    print('speed | linear | real-frequency orbit')
    for u,a,b in zip(x,lin(x),prof(x,.02,16,16,32,176)):print(u,a,b,flush=True)
    print('root phasor at resonance',prof([vr],.02,16,16,32,176,nu))
    for k,n,nt,ng,ns in [(6,10,8,16,96),(10,13,12,20,144)]:
        bounds=(0,.25,.5,.75,1.,1.2,1.3,1.4,1.5,1.6,1.8,2.,2.5,3.,4.)
        x,q=np.hstack([gl(a,b,k) for a,b in zip(bounds,bounds[1:])])
        print('quadrature',k,n,nt,ng,ns,'linear',q@lin(x),flush=True)
        for eps in (.02,.0001):
            print('orbit',eps,q@prof(x,eps,n,nt,ng,ns),flush=True)
