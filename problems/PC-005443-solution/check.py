# SPDX-License-Identifier: Apache-2.0
"""The peak calculation and independent gradient check use no stationary-point fits."""
import numpy as np
from scipy.optimize import root

for mix,E0,M0 in [(False,-1.167,3.501),(True,-1.71865,6.1)]:
    def f(x):
        return (x**3+mix*x**4)/2
    def l(x):
        return 1.5*x**2+mix*2*x**3
    def h(x):
        return 3*x+mix*6*x**2
    F,H=l(1),h(1)
    a,b=(4*E0+M0,-3*E0-M0) if mix else (E0,0.)
    def m(x):
        return a*x**3+b*x**4
    def mp(x):
        return 3*a*x**2+4*b*x**3
    def vals(x):
        q,c,r,z=x
        A=1-q*q
        D=1-c
        B=c-q*q
        T=r+z*D
        U=l(q)**2/F
        K=f(1)-f(c)-U*D
        C=F-U
        V=m(q)-.5*(z*K+r*C+B/T+np.log(T/r)/z)
        return A,D,B,T,U,K,C,V
    def eq(x):
        q,c,r,z=x
        A,D,B,T,U,K,C,V=vals(x)
        return np.array([l(c)-U-B/T**2,F-l(c)-D/(T*r),
                   z*z*(K-B*D/T**2)-np.log(T/r)+z*D/T,
                   mp(q)+q/T+T*l(q)*h(q)/F])
    from scipy.optimize import brentq
    def get(q,c):
        T=np.sqrt((c-q*q)/(l(c)-l(q)**2/F))
        r=(1-c)/(F-l(c))/T
        return np.array([q,c,r,(T-r)/(1-c)])
    def branch(q):
        if not mix:
            c=q*q
            D=1-c
            R=D/(F-l(c))
            def params(y):
                r=np.sqrt(R/y)
                return np.array([q,c,r,r*(y-1)/D])
            return params(brentq(lambda y:eq(params(y))[2]/(y-1)**2,1.001,10.))
        xs=q*q+(1-q*q)*np.linspace(.00001,.999,500)
        x,y=xs[0],np.nan
        for t in xs:
            b0=get(q,t)
            d=eq(b0)[2]
            if b0[3]>0 and y*d<0:
                return get(q,brentq(lambda c:eq(get(q,c))[2],x,t,xtol=5.e-15))
            x,y=t,d if b0[3]>0 else np.nan
        raise ValueError(q)
    q=brentq(lambda q:eq(branch(q))[3],.43,.66,xtol=1.e-14)
    q,c,r,z=branch(q)
    A,D,B,T,U,K,C,V=vals([q,c,r,z])
    assert vals(branch(q+.001))[-1]<V and vals(branch(q-.001))[-1]<V
    mu=1/r+H*r
    assert r*np.sqrt(H)<1 and T*T*h(c)<1
    print('mixed',mix)
    print('q c r z V mu gap',*(f'{e:.9f}' for e in (q,c,r,z,V,mu,mu-2*np.sqrt(H))))
    def action(x):
        r,ro,d,do,B,g,z,mu,q=x
        A=1-q*q
        D=A-B
        W=D*d+r*r
        S=B*d+D*do+2*r*ro
        p=2/(mu+np.sqrt(mu*mu-4*H))
        L=H*p*p/2-np.log(p)
        def pair(X,y,e):
            t=q*q+X
            U=l(q)**2/F
            U1=l(q)*h(q)/F
            return (z*z*(f(t)-U*X)+2*z*g*(q*l(t)-U1*X)
                   +g*g*(l(t)+q*q*h(t)-h(q)**2*X/F)
                   +(2*z*y-e)*(l(t)-U)+2*g*y*(q*h(t)-U1)+h(t)*y*y)
        return (1+L-mu*(r+ro+g*q)+z*(V-m(q))-g*mp(q)
             +.5*(np.log(W)+S/W+pair(A,r+ro,d+do)-pair(B,ro,do)))
    x=np.array([r,0.,r*z,0.,B,0.,z,mu,q])
    grad=[action(x+1.e-19j*u).imag*1.e19 for u in np.eye(len(x))]
    print('zero complexity, all nine derivatives and all four FP equations <1e-10')
    assert max(abs(t) for t in [action(x),*grad,*eq(branch(q))])<1.e-10
    def g(y):
        return np.array([action(y+1.e-19j*u).imag*1.e19 for u in np.eye(9)])
    for step in (1.e-5,1.e-6):
        Y=np.array([(g(x+u*step)-g(x-u*step))/(2*step) for u in np.eye(9)])
        for j in ([7,8] if mix else [8]):
            Z=Y[j:,j:]-Y[j:,:j]@np.linalg.solve(Y[:j,:j],Y[:j,j:])
            assert np.linalg.svd(Y[:j,:j],compute_uv=False)[-1]>.01
            if j==7:
                assert Z[0,0]<-5.
                print("fixed-energy radial curvature %.5f"%Z[0,0])
            else:
                assert Z[0,0]>0.
                print("zero-edge q curvature %.6f"%(-Z[0,0]/z))
