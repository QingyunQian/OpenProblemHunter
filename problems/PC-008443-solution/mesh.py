# SPDX-License-Identifier: Apache-2.0
import os, sys,time
from pathlib import Path
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):os.environ[key]="1"
import ctypes as ct
import numpy as np
from numpy import pi
from scipy.linalg import eigh
import tempfile
import subprocess
import os
libdir=tempfile.TemporaryDirectory()
sofile=os.path.join(libdir.name,'hh.so')
subprocess.run(['g++','-O3','-std=c++17','-march=native','-fno-math-errno','-fcx-limited-range','-fPIC','-shared','prop.cpp','-o',sofile],check=True)
lib=ct.CDLL(sofile)
N,D,V=ct.c_int,ct.c_double,ct.c_void_p
lib.calc.argtypes=[N,N,D,D,D,D,D,V,N,D,N,N,V,V]
lib.calc.restype=D
sx=np.array([[0.,1.],[1.,0.]])
sy=np.array([[0.,-1j],[1j,0.]])
sz=np.diag([1.,-1.])
def ham(W,k,mu,so,gap,B,wrap=False,ax=0.,ay=0.):
    d=np.zeros((4,4),complex)
    off=d.copy()
    for i,r in ((0,1.),(2,-1.)):
        sl=slice(i,i+2)
        q=k+r*ax
        d[sl,sl]=r*((4-2*np.cos(q)-mu)*np.eye(2)-so*np.sin(q)*sy)+B*sz
        off[sl,sl]=r*np.exp(1j*r*ay)*(-np.eye(2)-.5j*so*sx)
    d+=gap*np.kron(sx,np.eye(2))
    l=np.eye(W,k=1)
    if wrap:l[-1,0]=1
    b=np.kron(l,off)
    return np.kron(np.eye(W),d)+b+b.conj().T

def makepulse(M,C,omega,amp,field):
    t=np.arange(M*C)/M
    r=1/(2-2**(1/3))
    s=t[:,None]+np.array([0,r/2,.5,1-r/2])/M
    w=np.sin(pi*s/C)**2
    a,b=field
    return np.ascontiguousarray(np.stack([a*amp*np.cos(2*pi*s)*w,b*amp*np.sin(2*pi*s)*w],-1))


def shard(m,Lx,H,M,wrap,rank,total,B=.55):
    W=H*m-1+int(wrap)
    L=Lx*m
    e=m**-2
    mu,so,gap,B=.10*e,.9/m,.25*e,B*e
    omega=5*e
    C=6
    p=.8/m
    cut=.195*e
    fields=[(1.,0.),(2**-.5,2**-.5),(2**-.5,-2**-.5)]
    waves=[makepulse(M,C,omega,p,f) for f in fields]
    curves=np.zeros((len(fields),M*C,3),complex)
    a=np.zeros((M*C,3),complex)
    subcount=0
    for i in range(rank,L,total):
        k=2*pi*((i+.5)/L-.5)
        eig,psi=eigh(ham(W,k,mu,so,gap,B,wrap),driver='evd')
        assert eig[2*W-1]<0<eig[2*W]
        sub=np.sum(-eig[:2*W]<cut)
        subcount+=sub
        for j,wave in enumerate(waves):
            u=np.ascontiguousarray(psi[:,2*W-1::-1])
            err=lib.calc(W,wrap,k,mu,so,gap,B,u.ctypes.data,M*C,2*pi/(M*omega),4*m,int(sub),wave.ctypes.data,a.ctypes.data)
            assert err<2.e-9
            curves[j]+=a
    return m*curves/(Lx*H),subcount

def shortcuts(curves,sub):
    y=curves[:,:,0]
    yy=np.stack([y,y-curves[:,:,2],y-curves[:,:,1]])
    phase=np.arange(y.shape[-1])/y.shape[-1]
    ks=np.r_[16:21,28:33]
    w=np.sin(pi*phase)**4
    freq=np.r_[ks,-ks]
    S=yy@(np.exp(-2j*pi*phase[:,None]*freq)*(w/w.sum())[:,None])
    return S,sub
def spectrum(S):
    k=np.r_[16:21,28:33]
    return ((np.abs(S[...,:10])**2+np.abs(S[...,10:])**2)*(k/6)**2*.5).reshape(3,3,2,5).sum(-1)

# Integer inverse spacing, physical circumference, wall separation, steps per cycle, torus flag.
cases=[(m,48,20,m*m*28,wrap) for m in [1,2,3,4] for wrap in [0,1]]
cases.extend((m,48,20,m*m*44,wrap) for m in [2,4] for wrap in [0,1])
cases.extend((m,96,20,m*m*32,wrap) for m in [2,3] for wrap in [0,1])
cases.extend((m,48,28,m*m*28,wrap) for m in [2,3] for wrap in [0,1])

def generate(rank,count):
    dst=Path('driven')
    dst.mkdir(exist_ok=True)
    for i,args in enumerate(cases):
        f=dst/('%d.%d.npz'%(i,rank))
        if f.is_file():continue
        start=time.monotonic()
        S,sub=shortcuts(*shard(*args,rank,count))
        with f.with_suffix('.tmp').open('wb') as sink:
            np.savez(sink,S=S,sub=sub)
        f.with_suffix('.tmp').replace(f)
        print('saved',i,rank,args,sub,round(time.monotonic()-start,2),flush=True)
    print('DONE',rank)

def results(count,stop):
    th=[];a=[]
    for i,params in enumerate(cases[:stop]):
        zz=[];sub=0
        for rank in range(count):
            with np.load('driven/%d.%d.npz'%(i,rank),allow_pickle=False) as f:
                zz.append(f['S'])
                sub+=f['sub']
        S=np.sum(zz,axis=0)
        u=spectrum(S)
        print(params,sub,'powers',u[0].T,'ratio',u[0,1:]/u[0,0],'delta',u[0,1]-u[0,2])
        a.append(S);th.append([*params,sub])
    if stop==len(cases):
        np.savez_compressed('lines.npz',lines=a,params=th)
if __name__=='__main__':
    if sys.argv[1]=='--pack':results(*map(int,sys.argv[2:]))
    else:generate(*map(int,sys.argv[1:]))
