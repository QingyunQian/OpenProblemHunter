# SPDX-License-Identifier: Apache-2.0
"""Independent checks of the infrared matching and three shape factors."""
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre
from itertools import combinations
from math import pi, atan, sin, cos, log, log1p

coeff=1/(48*pi*pi)
def phi(z):
    if z>10:
        x=z**-2
        return x*(1/3+x*(-1/5+x*(1/7+x*(-1/9+x/11))))
    return 1-z*atan(1/z) if z else 1.

def density(k,c,v,N):
    # Euclidean frequency integral, divided by k^2
    def f(w):
        B=coeff/c*log1p(1/(k*k+(w/c)**2))
        F=N*phi(w/(k*v))/k**2
        return B*F/(B+F)
    def I(a,b):
        return quad(f,a,b,epsabs=1e-14,epsrel=1e-12,limit=300)[0]
    return (I(0,k)+I(k,1.)+I(1.,np.inf))/pi

def spectrum():
    for c,v,N in [(1.,1.,.5),(2.,.3,.1)]:
        for k in [1e-2,1e-3,1e-4,1e-5]:
            ratio=(density(k,c,v,N)-density(2*k,c,v,N))/(coeff*k)
            print("c v DOS k",c,v,N,k,"slope ratio %.6f"%ratio)
        assert abs(ratio-1)<.002

def sphere(order):
    t,w=roots_legendre(order)
    phi=np.arange(order*2)*pi/order
    S=np.sqrt(1-t[:,None]**2)
    x=np.broadcast_arrays(S*np.cos(phi),S*np.sin(phi),t[:,None])
    return np.stack(x,-1).reshape(-1,3),np.repeat(w,order*2)*pi/order

def vertex(normals,z,weights):
    f=z@normals.T
    b=np.maximum(f,0)
    res=0.
    for i in range(3):
        def shift(j):
            n=normals[j]
            r=n@normals[i]
            t=np.sqrt(1-r*r)
            return (n-r*normals[i])/t,(b[:,j]-r*b[:,i])/t
        u,d=shift((i+1)%3)
        v,e=shift((i+2)%3)
        c=-u@v
        res+=(weights*b[:,i])@((d*e+c*(d*d+e*e)/2)/np.sqrt(1-c*c))/3
    return res

def polyhedra(order):
    z,w=sphere(order)
    E=np.eye(3)
    cube=8*vertex(E,z,w)
    N=np.vstack((-E,np.ones(3)/np.sqrt(3)))
    simplex=sum(vertex(N[list(idx)],z,w) for idx in combinations(range(4),3))
    d=np.maximum(z,0).sum(1)+np.maximum(-z.sum(1),0)
    check=w@(d**3)/6
    a=pi/3
    m=np.array([[0.,-1.,0.],[-sin(a),cos(a),0.],[0.,0.,1.]])
    box=0
    for b in (-1,1):
        for c in (-1,1):
            box+=2*vertex(m*np.array([[1],[b],[c]]),z,w)
    target=1+(pi/2-a)/np.tan(a)
    print('order',order,'cube %.8f simplex %.8f vs %.8f skew %.8f vs %.8f'%
          (cube,simplex,check,box,target))
    assert abs(simplex-check)<1e-10
    if order>=300:
        assert abs(cube-1)<.00005 and abs(box-target)<.0001

def cone(a):
    # Integrate normal-weighted chords of fixed length r.
    # Central azimuth 0, slant distance s, partner at s+r cos(theta).
    u,w=roots_legendre(96)
    t=(1+u)*pi/2
    def moment(x):
        z=np.exp(-x) # r/s
        p=1+z*np.cos(t)
        d=z*z*np.sin(t)**2/(4*p*sin(a)**2)
        v=np.sqrt(p)*(1-2*cos(a)**2*d)/np.sqrt(1-d)
        return 2*pi*sin(a)*pi*(w@(v-1))/z**2
    pred=-pi*pi*cos(a)**2/(32*sin(a))
    for n in (32,128,512):
        # Difference of normalized moments at two radii cancels the tip.
        out=quad(moment,log(n),log(4*n),epsabs=1e-9)[0]/(24*log(4))
        print('alpha/pi %.3f n %d log2 %.8f vs %.8f'%(a/pi,n,out,pred))
    assert abs(out-pred)<1e-5

spectrum()
for order in (96,192,384):
    polyhedra(order)
for a in (pi/6,pi/4,pi/3):
    cone(a)


def regular_tetrahedron():
    # Support numbers equal to 1. Direct overlap by a common inward offset,
    # the four different faces in the local formula, and the exact angular mean.
    unit=np.array([[1.,1.,1.],[1.,-1.,-1.],[-1.,1.,-1.],[-1.,-1.,1.]])/np.sqrt(3)
    exact=.5+5*pi*np.sqrt(3)/12
    for m in (128,256,512):
        z,w=sphere(m)
        shifts=np.maximum(z@unit.T,0)
        direct=(np.sqrt(3)/8)*w@(shifts.sum(axis=1)**3)
        local=sum(vertex(unit[list(t)],z,w) for t in combinations(range(4),3))
        g=w@np.prod(shifts[:,:3],axis=1)
        print('regular tetrahedron',m,'D3 direct %.9f vertices %.9f exact %.9f triple %.9f'%(direct,local,exact,g))
        assert abs(local-direct)<1.e-10
    assert abs(g-(np.sqrt(3)/18-pi/36))<2.e-6
    assert abs(exact-direct)<3.e-5
    print('tetrahedron log amplitude %.10f'%(exact/(4*pi**4)))

regular_tetrahedron()
