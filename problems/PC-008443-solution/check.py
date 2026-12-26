# SPDX-License-Identifier: Apache-2.0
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

def run(W,L,M,C=6,omega=5.,amp=.8,B=.55,mu=.10,so=.90,gap=.25,wrap=False,strip=4,cut=.14,fields=None):
    fields=fields or [(1.,0.),(1/np.sqrt(2),1/np.sqrt(2)),(1/np.sqrt(2),-1/np.sqrt(2))]
    waves=[makepulse(M,C,omega,amp,f) for f in fields]
    curves=np.zeros((len(fields),M*C,3),complex)
    a=np.zeros((M*C,3),complex)
    subcount=0
    for k in 2*pi*((np.arange(L)+.5)/L-.5):
        eig,psi=eigh(ham(W,k,mu,so,gap,B,wrap),driver='evd')
        assert eig[2*W-1]<0<eig[2*W]
        sub=np.sum(-eig[:2*W]<cut)
        subcount+=sub
        for j,wave in enumerate(waves):
            u=np.ascontiguousarray(psi[:,2*W-1::-1])
            err=lib.calc(W,wrap,k,mu,so,gap,B,u.ctypes.data,M*C,2*pi/(M*omega),strip,int(sub),wave.ctypes.data,a.ctypes.data)
            assert err<1e-10
            curves[j]+=a
    return curves/(L*W),subcount


def calc(curves,sub,C=6,wn=2):
    y=curves[:,:,0]
    hot=y-curves[:,:,2]
    core=y-curves[:,:,1]
    def power(a,h):
        w=np.sin(pi*np.arange(a.shape[-1])/a.shape[-1])**(2*wn)
        z=np.fft.fft(w*a,axis=-1)/w.sum()
        k=np.arange(h*C-C//2+1,h*C+C//2)
        return (np.abs(z[...,k])**2+np.abs(z[...,-k])**2)@(k/C)**2/2
    for h in [3,5]:
        Y,Z,U=[power(a,h) for a in (y,hot,core)]
        a,b,c=Y[:3]
        cp=(b-c)/(b+c)
        e=(Z[1]-Z[2])/(b-c)
        f=(U[1]-U[2])/(b-c)
        print('h',h,'sub',sub,'%.7g %.7g %.7g ratio %.6f %.6f contrast %.6f delta %.6g edge %.6f hot %.6f'%(a,b,c,b/a,c/a,cp,b-c,1-f,1-e),flush=True)
        if len(Y)>3:
            print('ly/lin ; fixed Amax ± ; fixed Emax ± %.6f %.6f %.6f %.6f %.6f'%(Y[3]/a,Y[4]/a,Y[5]/a,Y[6]/a,Y[7]/a))

def gapcheck():
    k=np.linspace(0,pi,2049)
    u=np.cos(k)
    v=10.
    for x in u:
        xi=4-2*x-2*u-.10
        a=.9**2*(2-x*x-u*u)
        t=xi*xi+a+.55**2+.25**2-2*np.sqrt(.55**2*(xi*xi+.25**2)+xi*xi*a)
        v=min(v,np.sqrt(t.min()))
    lo=v-2.9*pi/2048
    print("grid gap %.7f lower %.6f"%(v,lo))
    assert lo>.195

def chirality(W,B,so=.9,gap=.25,mu=.1):
    for k in [0,.05,.10]:
        z,v=eigh(ham(W,k,mu,so,gap,B))
        y=np.repeat(np.arange(W),4)
        print('k',k,'field',B,'energy %.6f %.6f'%(z[2*W-1],z[2*W]),
              'rows',np.round(y@abs(v[:,2*W-1:2*W+1])**2,3))

def topology(B,n,so=.9,gap=.25,mu=.1):
    h=np.empty((n,n,4,4),complex)
    for i,k in enumerate(2*pi*np.arange(n)/n):
        for j,y in enumerate(2*pi*np.arange(n)/n):
            band=(4-2*np.cos(k)-2*np.cos(y)-mu)*np.eye(2)+so*(np.sin(y)*sx-np.sin(k)*sy)
            h[i,j]=np.kron(sz,band)+gap*np.kron(sx,np.eye(2))+B*np.kron(np.eye(2),sz)
    a,v=np.linalg.eigh(h)
    v=v[:,:,:,:2]
    def link(axis):
        z=np.linalg.det(v.conj().swapaxes(-1,-2)@np.roll(v,-1,axis=axis))
        return z/abs(z)
    x,y=link(0),link(1)
    phase=np.angle(x*np.roll(y,-1,0)/(y*np.roll(x,-1,1)))
    print("Chern grid",n,B,'gap %.7f C %.5f'%(a[:,:,2].min(),phase.sum()/(2*pi)))
    assert abs(abs(phase.sum()/(2*pi))-(abs(B)>.3))<1.e-8

def test_step():
    from scipy.linalg import expm
    for wrap in [False,True]:
        W=6
        k=.34
        a,b=.3,-.1
        v=np.array([[a,b]*4],float)
        e,z=eigh(ham(W,k,.1,.9,.25,.55,wrap))
        u=np.ascontiguousarray(z[:,:2*W])
        out=np.empty(3,complex)
        dt=.03
        def H(ax,ay):
            return ham(W,k,.1,.9,.25,.55,wrap,ax,ay)
        exact=expm(-1j*dt*H(a,b))@u
        t=1e-5
        current=0j
        for ax,ay,d in ((t,0,1),(0,t,1j)):
            V=(H(a+ax,b+ay)-H(a-ax,b-ay))/(2*t)
            current-=.5*d*np.real(np.vdot(u,V@u))
        normerr=lib.calc(W,wrap,k,.1,.9,.25,.55,u.ctypes.data,1,dt,1,2,v.ctypes.data,out.ctypes.data)
        assert abs(current-out[0])<1.e-8
        assert np.linalg.norm(exact-u)<1.e-5
        print('one-step check',wrap,'%.3g'%np.linalg.norm(exact-u))

def report(W,L,M,wrap=False,B=.55,fields=None,amp=.8,cut=.195,C=6,extra=False):
    print('W,L,M,C,A,B,cut,wrap',W,L,M,C,amp,B,cut,wrap,flush=True)
    v,k=run(W,L,M,C,amp=amp,wrap=wrap,B=B,fields=fields,cut=cut)
    calc(v,k,C)
    if extra:
        print('alternate window')
        calc(v,k,C,wn=3)

if __name__=='__main__':
    test_step()
    gapcheck()
    for B in (.55,-.55,.10):
        for L in (25,51):
            topology(B,L)
    chirality(32,.55)
    chirality(32,-.55)
    q=1/np.sqrt(2)
    from scipy.optimize import minimize_scalar
    slope=lambda x: np.sin(x)*np.sin(x/12)**2-np.cos(x)*np.sin(x/6)/12
    p=-minimize_scalar(lambda x:-slope(x),bounds=(6*pi,7*pi),method='bounded').fun
    print("E peak ratio %.8f"%p)
    fields=[(1.,0.),(q,q),(q,-q),(0.,1.),(1.,1.),(1.,-1.),(p,p),(p,-p)]
    report(32,64,40,fields=fields,extra=True)
    report(32,64,40,wrap=True)
    report(32,64,64)
    report(32,96,32)
    report(32,64,32,cut=.14)
    report(24,48,32)
    report(24,48,32,wrap=True)
    report(24,48,32,B=-.55)
    report(24,48,32,B=.10)
    report(24,48,32,amp=.008)
    report(24,48,32,C=10)
