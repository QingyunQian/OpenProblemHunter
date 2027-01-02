"""Local response and a stationary two-point observable for P1 and P2."""
import sys,json,time
from itertools import chain as itertools_chain
import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import gmres,LinearOperator
from pyscf import scf,lib
from fragment import make,load,weak,BASIS
lib.num_threads(1)
def herm(a):
    return (a+a.conj().T)/2
def ip(a,b):
    return np.vdot(a,b).real
def field(q):
    mol=make(q)
    mf=scf.DHF(mol)
    mf.with_ssss=True
    mf._coulomb_level='SSSS'
    mf.with_gaunt=False
    mf.with_breit=False
    mf.direct_scf_tol=1e-16
    mf.conv_tol=2e-14
    mf.conv_tol_grad=2e-10
    mf.max_cycle=110
    return mf
def op(mf):
    w=1e21*sum(weak(mf.mol,j,4) for j in range(4))
    z=np.zeros_like(w)
    return np.block([[z,w],[w.conj().T,z]])
class Point:
    def __init__(self,q,c):
        self.mf=field(q)
        self.c=c
        self.s=herm(c.conj().T@self.mf.get_ovlp()@c)
        self.w=herm(c.conj().T@op(self.mf)@c)
        self.h=herm(c.conj().T@self.mf.get_hcore()@c)
        self.first=len(c)//2
        self.last=self.first+self.mf.mol.nelectron
    def jk(self,d):
        f=self.mf.get_veff(dm=herm(self.c@d@self.c.conj().T))
        return herm(self.c.conj().T@f@self.c)
    def phi(self,d):
        f=self.h+self.jk(d)
        e,u=eigh(f,self.s,driver='gvd')
        o=u[:,self.first:self.last]
        assert e[self.last]-e[self.last-1]>.01 and e[self.first]-e[self.first-1]>1e4
        # One Rayleigh residual refinement at fixed F. This removes
        # contamination from the very deep negative-energy spectrum.
        idx=np.r_[0:self.first,self.last:len(e)]
        v=u[:,idx]
        ha=herm(o.conj().T@f@o)
        ds=herm(o.conj().T@self.s@o)
        err=f@o-self.s@o@np.linalg.solve(ds,ha)
        shift=(v.conj().T@err)/(e[self.first:self.last][None,:]-e[idx,None])
        assert np.linalg.norm(shift)<1.e-7
        t=o+v@shift
        return herm(t@np.linalg.solve(t.conj().T@self.s@t,t.conj().T))
class Reference:
    def __init__(self,q):
        self.q=q
        mf=field(q)
        mf.kernel()
        assert mf.converged
        self.c=mf.mo_coeff
        self.p=Point(q,self.c)
        m=self.p.first
        f=self.p.last
        self.d=np.diag(mf.mo_occ).astype(np.complex128)
        assert np.array_equal(np.flatnonzero(mf.mo_occ),np.arange(m,f))
        e=mf.mo_energy
        self.lin=np.zeros((2*m,2*m))
        for i in range(m,f):
            for j in itertools_chain(range(m),range(f,2*m)):
                self.lin[i,j]=self.lin[j,i]=1/(e[i]-e[j])
        self.gap=e[f]-e[f-1]
        self.err=np.linalg.norm(self.p.phi(self.d)-self.d)
        assert self.err<1e-8 and self.gap>.1
        self.z=self.p.w+self.p.jk(self.response(self.lin*self.p.w))
        self.zerr=np.linalg.norm(self.z-self.p.w-self.p.jk(self.lin*self.z))/np.linalg.norm(self.z)
        self.offset=ip(self.z,self.p.phi(self.d)-self.d)
        assert self.zerr<1e-8
        print('Lagrangian residual',self.offset,flush=True)
        print('fixed point, saddle, gap, value, elapsed CPU',self.err,self.zerr,self.gap,ip(self.d,self.p.w),time.process_time(),flush=True)
    def response(self,b):
        def pack(x):
            return np.ascontiguousarray(x).view('f8').ravel()
        def unpack(x):
            return herm(np.ascontiguousarray(x).view('c16').reshape(b.shape))
        def apply(x):
            return x-pack(self.lin*self.p.jk(unpack(x)))
        y=pack(b)
        n=len(y)
        op=LinearOperator((n,n),matvec=apply,dtype=float)
        v,code=gmres(op,y,rtol=2e-10,atol=1e-14,restart=45,maxiter=3)
        assert code==0
        return unpack(v)
    def direction(self,i,u):
        d=self.d
        w=self.p.w
        h0=.018
        g={}
        for h in (h0,2*h0):
            for sign in (-1,1):
                a=h*sign
                p=Point(self.q+a*u,self.c)
                f=p.phi(d)-d
                g[a]=[p,f,ip(p.w-w,d)+ip(self.z,f)]
        def diff(y,h):
            return (g[h][y]-g[-h][y])/(2*h)
        def d1(y):
            return (4*diff(y,h0)-diff(y,2*h0))/3
        r=self.response(d1(1))
        grad=ip(w,r)+ip((4*(g[h0][0].w-g[-h0][0].w)-(g[2*h0][0].w-g[-2*h0][0].w)/2)/(6*h0),d)
        for a,entry in g.items():
            p=entry[0]
            x=d+a*r
            residual=p.phi(x)-x
            entry.append(ip(p.w-w,d)+a*ip(p.w,r)+ip(self.z,residual))
        def sec(y,h):
            return (g[h][y]+g[-h][y]-2*self.offset)/h**2
        def d2(y):
            return (4*sec(y,h0)-sec(y,2*h0))/3
        print(json.dumps(dict(mode=i,P1=d1(2),P1alt=grad,P2=d2(3),partial=d2(2),
              half=[diff(2,h0),sec(3,h0)],full=[diff(2,2*h0),sec(3,2*h0)],
              cpu=time.process_time())),flush=True)
if __name__=='__main__':
    q,m,_=load()
    model=Reference(q)
    for i in map(int,sys.argv[2:]):
        model.direction(i,m[i])
