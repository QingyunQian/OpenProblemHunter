# SPDX-License-Identifier: Apache-2.0
"""Trace the complexity edge and test the outlier equation at and off its minimum."""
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
    def action(x):
        r,ro,d,do,B,g,z,mu,V,q=x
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
    def gradient(x):
        return np.array([action(x+1.e-18j*u).imag*1.e18 for u in np.eye(10)])
    def edge(x):
        return np.r_[gradient(x)[:8],action(x)]
    x=np.array([.312,0,.312*.507,0,.0267,0.,.507,6.013,-1.69824,.59091] if mix else [.54,0.,.54*.593,0.,0.,0.,.593,3.4717,-1.15723,.50944])
    def solve(fn,x):
        jac=lambda x:np.array([(fn(x+v)-fn(x-v))/2.e-6 for v in np.eye(len(x))*1.e-6]).T
        y=root(fn,x,jac=jac,tol=1.e-11)
        assert np.max(abs(fn(y.x)))<2.e-9
        return y.x
    for i in range(51):
        q=x[-1]+(.003 if i else 0.)
        x=np.r_[solve(lambda y:edge(np.r_[y,q]),x[:-1]),q]
    x=solve(lambda y:np.r_[edge(y),gradient(y)[-1]],x)
    def probe(x):
        r,ro,d,do,B,g,z,mu,V,q=x
        A=1-q*q
        p=2/(mu+np.sqrt(mu*mu-4*H))
        G=np.eye(5)
        O=np.array([[B,ro],[ro,-do]])
        D=np.array([[A-B,r],[r,-d]])
        G[1:,1:]=np.block([[D+O,-O],[-O,O-D]])
        n,u,t,U,T=np.eye(5)
        s=q*n+u
        y=g*n+t
        dot=lambda x,y:x@G@y
        out=lambda x,y:np.outer(x,y@G)
        P=np.eye(5)-out(s,s)
        dual=np.linalg.inv(G)
        v=y-p*dual[:,1]+p*z*dual[:,2]
        h3=lambda x:3+mix*12*x
        M=(6*a*q+12*b*q*q)*out(n,n)
        for fac,sj,yj in [(1,s,y),(-1,q*n-U,g*n-T)]:
            c=dot(s,sj)
            M-=fac*((z*h(c)+dot(s,yj)*h3(c))*out(sj,sj)+h(c)*(out(sj,yj)+out(yj,sj)))
        w=(z*l(q)+g*h(q))*(u+U)+l(q)*(t+T)
        M+=(h3(q)*dot(w,u)*out(n,n)+h(q)*(out(n,w)+out(w,n)))/F
        K=P@M@P
        Z=P@out(n,n)@P*h(q)**2/F
        test=(np.eye(5)/p+K+p*Z)@v+gradient(x)[-1]*P@n
        roots=np.linalg.eigvals(np.block([[-K,-Z],[np.eye(5),np.zeros((5,5))]]))
        modes=[y.real for y in roots if y.real>np.sqrt(H) and abs(y.imag)<1.e-6]
        mass=dot(v,v)-p*p*h(q)**2/F*g*g
        assert np.linalg.norm(test)<1.e-9 and mass>0 and len(modes)==1
        lam=mu-modes[0]-H/modes[0]
        return V,lam,mass
    print('mixture',mix)
    r,ro,d,do,B,g,z,mu,V,q=x
    print("q E mu g beta",*(f"{y:.9f}" for y in (q,V,mu,g,z)))
    E,lam,mass=probe(x)
    assert abs(lam)<1.e-10 and g<0 and z>0
    print("zero-mode residual <1e-10, mass %.9f"%mass)
    p=2/(mu+np.sqrt(mu*mu-4*H))
    for step in (.001,.0001):
        (Em,lm,_),(Ep,lp,_)=[probe(np.r_[solve(lambda y:edge(np.r_[y,s]),x[:-1]),s])
                            for s in (q-step,q+step)]
        E2=(Em+Ep-2*E)/step**2
        predict=z*E2*g*(1-H*p*p)/mass
        actual=(lp-lm)/(2*step)
        assert lm>0>lp and E2>0 and abs(actual/predict-1)<.003
        print("step %g   lambda left/right %.8f %.8f   slope %.5f  predicted %.5f"%(step,lm,lp,actual,predict))
