"""Pulse endpoints, a tilted foliation and the joint clock-source measurement."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.linalg import expm
from math import log, sin, cos, sqrt, pi

def time_test(R,T=63.,D=9.):
    errors=[]
    for mu in (4e-4,2e-4,1e-4,5e-5):
        # c=1, a finite weak-field chart with an emitter at r=D.
        # As a check we use the exact metric operations for the truncated metric.
        f=lambda r:(1-(r/D)**2)**2
        h=lambda t:2*sin(.41*t+.17)
        dh=lambda t:.82*cos(.41*t+.17)
        change=lambda t,r:t+mu*f(r)*h(t)
        inv=lambda y,r:brentq(lambda t:change(t,r)-y,y-.01,y+.01,xtol=1.e-14)
        N=lambda r:sqrt(1-2*mu/max(R,r))
        n=lambda r:sqrt(1+2*mu/max(R,r))/N(r)
        delay=quad(n,0,D,points=[R],epsabs=1.e-12)[0]
        t0,t1=delay,delay+T/N(D)
        y0,y1=change(t0,0),change(t1,0)
        naive=quad(lambda y:N(0)/(1+mu*dh(inv(y,0))),t0,t1,epsabs=1.e-12)[0]
        correct=quad(lambda y:N(0)/(1+mu*dh(inv(y,0))),y0,y1,epsabs=1.e-12)[0]
        tau=(t1-t0)*N(0)
        assert abs(tau-correct)<1.e-11 and abs(tau-naive)>1.e-7
        # Integrate the transformed radial null ray independently.
        def ray(yemit):
            from scipy.integrate import solve_ivp
            def rhs(r,y):
                t=inv(y[0],r)
                return [-n(r)*(1+mu*f(r)*dh(t))-4*mu*r/D**2*(1-(r/D)**2)*h(t)]
            for r0,r1 in [(D,R),(R,0)]:
                a=solve_ivp(rhs,[r0,r1],[yemit],rtol=3e-13,atol=1e-14,method='DOP853')
                assert a.success
                yemit=a.y[0,-1]
            return yemit
        null_err=max(abs(ray(0)-y0),abs(ray(T/N(D))-y1))
        assert null_err<2.e-10
        dt=delay-(D+2*mu*(1+log(D/R)))
        err=tau-T*(1-mu/R+mu/D)
        errors.append((err,dt))
        print('R %.1f mu %.7f tau %.10f gauge delta %.2e naive delta %.4e null delta %.2e linear error %.4e'%
              (R,mu,tau,correct-tau,naive-tau,null_err,err))
    ratios=np.array(errors[:-1])/np.array(errors[1:])
    assert np.max(abs(ratios-4))<.01

def joint():
    # One phase period. Dimensionless simulated parameters are for testing only.
    d=24
    N=4096
    T=63.
    D=9.
    R=np.array([1.,2.])
    mu=4e-4
    tau=T*(1.-mu/R+mu/D)
    dE=2*pi
    levels=np.arange(d)*dE
    xs=np.arange(N)/N
    A=np.exp(1j*np.outer(xs,levels))/sqrt(N)
    assert np.linalg.norm(A.conj().T@A-np.eye(d))<1e-12
    src=np.array([np.sqrt(.42),np.sqrt(.58)*np.exp(.7j)])
    Hs=np.array([.15,.24])
    P=np.eye(2)
    U=expm(-1j*T*(np.kron(np.diag(Hs),np.eye(d))
                   +np.kron(P,np.diag(levels))
                   +np.kron(np.diag(mu/D-mu/R),np.diag(levels))))
    jointpsi=(U@np.kron(src,np.ones(d)/sqrt(d))).reshape(2,d)
    amp=jointpsi@A.T
    p=np.sum(abs(amp)**2,axis=0)
    analytic=np.array([np.abs(np.mean(np.exp(1j*np.outer(xs-t,levels)),axis=1))**2*d/N
                       for t in tau])
    assert np.max(abs(p-abs(src)**2@analytic))<2e-14
    assert abs(p.sum()-1)<1e-12
    # A rotated source measurement after ideal phase compensation.
    V=np.array([[1,1],[1,-1]])/sqrt(2)@np.diag(np.exp(1j*Hs*T))
    jointp=abs(V@amp)**2
    assert np.max(abs(jointp.sum(axis=0)-p))<1.e-14
    assert np.linalg.norm(jointp[0]-.5*p,1)>.01
    print('branch intervals',tau,'total %.12f'%p.sum())
    print('source plus probability %.10f, minus %.10f'%tuple(jointp.sum(axis=1)))
    print('source plus L1 difference from incoherent prediction %.10f'%np.linalg.norm(jointp[0]-.5*p,1))
    # Directly attach normalized gating records and compare with the Gram formula.
    for g in (0j,1+0j,.3+.4j):
        rec=np.array([[g,sqrt(1-abs(g)**2)],[1,0]],complex)
        wave=np.einsum('as,st,sr->atr',V,amp,rec)
        traced=(abs(wave)**2).sum(axis=2)
        law=np.einsum('as,st,au,ut,su->at',V,amp,V.conj(),amp.conj(),rec@rec.conj().T)
        assert np.allclose(traced,law,atol=1e-13,rtol=0)
        assert np.max(abs(traced.sum(axis=0)-p))<1e-13
        if not g: assert np.max(abs(traced[0]-.5*p))<1e-13
        print('record overlap',g,'plus',float(traced[0].sum()))
    for d in (8,24,96,384):
        # Use the periodic analytic ratio, stable around zero.
        y=(xs-tau[0]+.5)%1.-.5
        law=(np.sinc(d*y)/np.sinc(y))**2*d/N
        outside=law[abs(y)>.04].sum()
        assert abs(law.sum()-1)<1e-12
        assert outside <= 1/(d*np.sin(.04*pi)**2)
        print('levels',d,'outside 0.04 %.8f'%outside)

if __name__=='__main__':
    time_test(1.)
    time_test(2.)
    joint()
