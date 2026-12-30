"""Protocol identity and a replica-symmetric branch comparison. SPDX-License-Identifier: Apache-2.0"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import hyp1f1
from itertools import product

def protocol():
    # A finite sign orbit of orthogonal couplings and all initial states.
    # Invariance suffices, so this is an exact finite test of the factorization.
    N=8
    O=np.linalg.qr(np.random.default_rng(5438).normal(size=(N,N)))[0]
    H=O.T@np.diag([1]*2+[-1]*6)@O
    S=np.array(list(product([-1,1],repeat=N)))
    Js=H[None,:,:]*S[:,:,None]*S[:,None,:]
    e=np.einsum('si,kij,sj->sk',S,Js,S)/2
    for T in (.19,.21,.23):
        f=np.exp(e/T)
        joint=f/f.sum()
        plant=f/f.sum(1,keepdims=True)/len(S)
        tv=np.abs(joint-plant).sum()/2
        assert tv<1e-12
        print('conditional sign orbit T',T,'total variation below 1e-12')
    # Radial statistic of the full Haar model by two independent integrals.
    n=100
    r=30
    for T in (.19,.21,.23):
        a,b=r/2,(n-r)/2
        z=n/T
        def f(x):return np.exp((a-1)*np.log(x)+(b-1)*np.log1p(-x)+z*(x-1))
        def I(j):
            return quad(lambda x:x**j*f(x),0,1,epsabs=1e-100,epsrel=2e-11)[0]
        p=I(1)/I(0)
        assert abs(p-r/n*hyp1f1(a+1,n/2+1,z)/hyp1f1(a,n/2,z))<1e-10
        print('Haar T %.2f mean H/N %.6f'%(T,.5-p))

alpha=.3
h=2*alpha-1
def R(x):
    s=np.sqrt(1+4*x*(x+h))
    return 2*(x+h)/(1+s)
def D(x):
    y=R(x)
    return (1-y*y)/(1+2*x*y)
def moment(l,j):
    return 2*np.exp(-.5*l)/np.sqrt(2*np.pi*l)*quad(lambda t:
        np.exp(-.5*t*t/l)/np.cosh(t)**(2*j-1),0,35,epsabs=1e-13)[0]
def L(q,b):return b*(R(b)-R(b*(1-q)))
def target(q,b):return 1-q-moment(L(q,b),1)
def chi(r,a):
    return np.array([2*r-a,3*r-2*a])
def rom(q,b,fix):
    m=b*b*D(b*(1-q))
    k=2*m-L(q,b)/q
    l=L(q,b) if not fix else brentq(lambda z:moment(z,1)+q-1,.01,100)
    h1=moment(l,1)
    h2=moment(l,2)
    assert abs((moment(l+1e-5,1)-moment(l-1e-5,1))/2e-5+h2)<1e-8
    r=h2/(1-m*h2)
    a=(2*h2-h1)/(1-k*(2*h2-h1))
    assert min(r,a)>0
    return chi(r,a)
def sphere(q,b):
    m=(1-q)**-2
    return chi(1/(m-3*b*b*q),1/(2*m-1/(1-q)-3*b*b*q))
def emit(qea,q,c,t,base):
    assert np.all(np.abs(t-base)>1e-10)
    print("step %.7f"% (q-qea),"split / change",np.round((c-t)/(t-base),5))
    print('  qEA %.6f q %.6f fixed'% (qea,q),np.round(c,6),'typical',np.round(t,6),
          'relative split',np.round(c/t-1,4))
def compare():
    for T in [.19,.21,.23]:
        b=1/T
        q0=brentq(lambda q:target(q,b),.90,.999)
        assert np.allclose(rom(q0,b,True),rom(q0,b,False))
        print('ROM T',T)
        for d in [.10,.20]:
            q=q0+d*(1-q0)
            b2=brentq(lambda bb:target(q,bb),3,8)
            emit(q0,q,rom(q,b,True),rom(q,b2,False),rom(q0,b,False))
            print('  substituting saddle source away from saddle',np.round(rom(q,b,False),6))
    T=.59
    q0=(1+np.sqrt(1-8*T*T/3))/2
    print('spherical p=3 T',T)
    for d in [.10,.20]:
        q=q0+d*(1-q0)
        b2=1/np.sqrt(1.5*q*(1-q))
        emit(q0,q,sphere(q,1/T),sphere(q,b2),sphere(q0,1/T))
if __name__=='__main__':
    protocol()
    compare()
    print('PASS')
