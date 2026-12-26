"""First-hit importance sampling for the two-time active DMFT map.
Python 3, numpy, scipy, C++17. One thread. No network or external input files.
"""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[v]='1'
import ctypes
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad_vec

# Quadratic, one-sided potential with k=1. H stored only on the contact set.
cpp=r"""
#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
extern "C" void tally(int n,int count,double d,const double* B,const double* D,
    const double* Z,const double* U,const int* A,double* K,double* C,double* R,
    double* summary,int scheme){
    vector<int> J(n);
    vector<double> f(n),H(n*n),g(n);
    double half=0.5*d;
    for(int r=0;r<count;r++){
        int a=A[r];
        auto z=Z+r*n;
        auto dist=D+n*a;
        double w=n-1,E=0;
        if(scheme==0){
            double b=1e90;
            for(int i=0;i<a;i++){
                b=min(b,z[i]-z[a]+dist[i]);
                if(b<=0) break;
            }
            if(b<=0)continue;
            double p=-expm1(-b);
            E=-log1p(-p*U[r]);
            w*=p;
            for(int i=a;i<n;i++)g[i]=z[i]-z[a]+dist[i]-E;
        } else {
            // Independent cross-check with a random free-contact time.
            E=-log(U[r]);
            int m=0;
            for(int i=0;i<n;i++){
                g[i]=z[i]-z[a]+dist[i]-E;
                m+=g[i]<0;
            }
            if(g[0]<=0)continue;
            w/=m;
            a=1;
        }
        summary[0]+=w;summary[1]+=w*w;
        int c=0;
        for(int i=a;i<n;i++){
            if(g[i]>=0)continue;
            double h=g[i];
            for(int l=0;l<c;l++)h+=d*B[i*n+J[l]]*f[l];
            if(h>=0)continue;
            f[c]=-h/(1+half);
            J[c]=i;
            K[i]+=w*(1-f[c]);
            auto row=H.data()+n*c;
            for(int j=0;j<c;j++)row[j]=(1-half)*B[i*n+J[j]];
            for(int l=1;l<c;l++){
                double scale=d*B[i*n+J[l]];
                auto prev=H.data()+n*l;
                for(int j=0;j<l;j++)row[j]-=scale*prev[j];
            }
            for(int j=0;j<c;j++)row[j]/=1+half;
            row[c]=1;
            for(int j=0;j<=c;j++){
                C[n*i+J[j]]+=w*f[c]*f[j];
                R[n*i+J[j]]+=w*row[j];
            }
            c++;
        }
        summary[2]+=c>0;
        summary[3]+=c;
    }
}
"""

def compile_tally(tmp):
    path=str(Path(tmp)/'hit.so')
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-shared','-fPIC',
                    '-x','c++','-','-o',path],input=cpp,text=True,check=True)
    tally=ctypes.CDLL(path).tally
    tally.restype=None
    real=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    ints=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
    I=ctypes.c_int
    tally.argtypes=[I,I,ctypes.c_double,real,real,real,real,ints,real,real,real,real,I]
    return tally

def empty(n):
    return np.zeros(n),np.zeros((n,n)),np.zeros((n,n))

def free(x,d):
    K,C,R=x
    # G_ii=1. Trapezoidal integration of the free propagator equation.
    n=len(K)
    G=np.eye(n)
    last=np.zeros(n)
    last[0]=-K[0]
    for i in range(1,n):
        h=0.5*d
        # integral excluding upper end. At the lower end G[j,j]=1.
        b=d*(R[i,:i]@G[:i,:i])-h*R[i,:i]
        a=h*R[i,i]-K[i]
        G[i,:i]=(G[i-1,:i]+h*(last[:i]+b))/(1-h*a)
        last[:i]=a*G[i,:i]+b
        last[i]=-K[i]
    assert G.min()>=0
    P=d*G
    P[:,0]*=.5
    np.fill_diagonal(P,0.5*d)
    P[0,0]=0.
    B=np.zeros_like(G)
    B[:,0]=P.sum(axis=1)
    if C[1,1]>0:
        B[:,1:]=P[:,1:]@np.linalg.cholesky(C[1:,1:])
    else:
        assert not C.any()
    V=B@B.T
    v=V.diagonal()/2
    D=np.ascontiguousarray(v[:,None]+v[None,:]-V)
    return G,B,D,v

def apply(tally,x,d,reps,seed,scheme=0):
    G,B,D,v=free(x,d)
    n=len(v)
    rng=np.random.default_rng(seed)
    K,C,R=empty(n)
    stat=np.zeros(4)
    for first in range(0,reps,32):
        A=np.tile(np.arange(1,n,dtype=np.int32),min(32,reps-first))
        U=rng.random(len(A))
        Z=rng.standard_normal((len(A),n))@B.T
        tally(n,len(A),d,G,D,Z,U,A,K,C,R,stat,scheme)
    count=reps*(n-1)
    C+=np.tril(C,-1).T
    # scaled packing fraction 3
    y=tuple(m*(1.5/count) for m in (K,C,R))
    return y,v,stat/count

def dilute(t,s):
    # Closed one-dimensional quadrature for zero kernel input.
    def integrand(z):
        a=-np.expm1(-z)
        b=a-z
        l=z/a-1 if z else 0
        m1=np.exp(-0.5*l*l)/np.sqrt(2*np.pi)
        m2=l*m1+ndtr(-l)
        m3=(l*l+2)*m1
        c=-np.expm1(-(z-t+s))
        e=c-z+t-s
        return np.array([m1-a*m2-b*m1,
                         a*c*m3+(a*e+b*c)*m2+b*e*m1 if z>=t-s else 0.,
                         np.exp(s-t)*m1 if z>=t-s else 0.])
    return 1.5*quad_vec(integrand,0,t,points=[t-s],epsabs=1e-12)[0]

def rel(new,base):
    return np.array([np.linalg.norm(u-v)/np.linalg.norm(v) for u,v in zip(new,base)])

def record(x,d):
    K,C,R=x
    j=int(round(1/d))
    return np.array([K[-1],C[-1,-1],R[-1,-1],C[-1,-1-j],R[-1,-1-j],
                     K[-j-1],C[-1-j,-1-j],free(x,d)[3][-1]])

def run(tally,m,reps,seed):
    d=8/m
    z=empty(m+1)
    first,v,a=apply(tally,z,d,reps,seed)
    x=first
    for it in range(1,16):
        y,v,a=apply(tally,x,d,reps,seed)
        err=rel(y,x)
        x=y
        if max(err)<0.002:break
    print('grid, reps, seed, evaluations, last residuals',m,reps,seed,it+1,err)
    print('D8 and sampling diagnostics',v[-1],a)
    print('endpoint sample',record(x,d))
    print('relative change from first map',rel(x,first))
    return x

def average(xs):
    return tuple(np.mean(s,axis=0) for s in zip(*xs))
def hard_limit():
    # Unoverlapped start. Anchoring the first sampled penetration, the
    # shifted free parabola releases a hard contact at t_a - N.
    # The depth is integrated out since these observables don't use it.
    rng=np.random.default_rng(29662)
    for t in (1,8):
        d=.05
        a=d*np.arange(1,round(t/d)+1)
        vals=[]
        for _ in range(12):
            N=rng.standard_normal((4096,len(a)))
            p=-np.expm1(-np.maximum(0,d*d/2-d*N))
            f=np.maximum(0,a-N-t)
            def est(x): return (x*p).mean(axis=0).sum()
            vals.append([est(f>0),1.5*est(f*f),1.5*est((a<=t-1)*f*(f+1))])
        def exact(lag):
            def moment(z):
                # integral of u phi(u) (u-z)(u-z+lag) over u>z
                return 2*np.exp(-z*z/2)/np.sqrt(2*np.pi)+(lag-2*z)*ndtr(-z)
            return 1.5*quad_vec(moment,lag,t,epsabs=1.e-12)[0]
        print('hard exact contact, C(t,t), C(t,t-1)',t,ndtr(t)-.5,exact(0),exact(1))
        report('hard first hits',vals)
    print('hard long-time limits, ordinary probability upper bound at t=8',
          .5,.75,1.5*ndtr(-1),ndtr(-4))



def report(name,ys):
    xs=np.array(ys)
    print(name,'mean',xs.mean(axis=0),'SE',xs.std(axis=0,ddof=1)/np.sqrt(len(xs)))

def main(tally):
    np.set_printoptions(precision=6,suppress=True,linewidth=170)
    hard_limit()
    tests=[(1,1),(4,3),(8,7),(8,8)]
    for t,s in tests:print('dilute exact',t,s,dilute(t,s))
    for m,reps,seeds in [(80,1024,4),(160,768,5),(240,384,3)]:
        d=8/m
        # independent seeds, common numbers across iterations for each seed
        xs=[run(tally,m,reps,7300+m+j) for j in range(seeds)]
        report('converged', [record(x,d) for x in xs])
        x=average(xs)
        if m==160:
            refs=[]
            for j in range(6):
                (K,C,R),_,_=apply(tally,empty(m+1),d,reps,9600+j)
                refs.append([[K[int(t/d)],C[int(t/d),int(s/d)],R[int(t/d),int(s/d)]] for t,s in tests])
            report('dilute estimate',refs)
            for scheme in (0,1):
                ys=[apply(tally,x,d,reps,9900+100*scheme+j,scheme)[0] for j in range(6)]
                y=average(ys)
                print('fresh scheme',scheme,'relative residual',rel(y,x))
                u,v=average(ys[:3]),average(ys[3:])
                print('half difference',0.5*rel(u,v))
                report('fresh map', [record(z,d) for z in ys])
        if m!=80:
            down=(x[0][::m//80],x[1][::m//80,::m//80],x[2][::m//80,::m//80])
            print('relative to coarse',rel(down,base))
        else:base=x

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        main(compile_tally(tmp))
