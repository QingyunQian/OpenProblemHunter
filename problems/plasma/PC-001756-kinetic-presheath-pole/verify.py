"""PC-1756. Local temporal dispersion, density-conserving kinetic electrons."""
import numpy as np
from scipy.special import wofz
from scipy.optimize import root
def Z(z):return 1j*np.sqrt(np.pi)*wofz(z)
def dispersion(w,k,E,mu=1836.,theta=.1,u=0.,nu=0.,kind=1):
    S=theta-1j*E/k
    zi=(w/k-u)/np.sqrt(2*S)
    ion=(1+zi*Z(zi))/S
    if kind==0:e=1
    else:
        U=1+(1j*E/k if kind!=2 else 0.)
        b=k*np.sqrt(2*mu*U)
        z=(w+1j*nu)/b
        e=(1+z*Z(z))/(1+1j*nu*Z(z)/b)
        if kind==3:e/=U
    return k*k+e+ion
def solve(k,E,mu=1836.,theta=.1,u=0.,nu=0.,kind=1,direction=1):
    def fun(x):
        D=dispersion(x[0]+1j*x[1],k,E,mu,theta,u,nu,kind)
        return [D.real,D.imag]
    r=root(fun,[k*(u+direction*np.sqrt(1+3*theta)),0.],tol=1.e-12)
    assert max(abs(r.fun))<1e-9,(r.x,r.fun)
    return complex(*r.x)
def certificate():
    from mpmath import iv
    iv.dps=55
    R=iv.mpf; C=iv.mpc
    k=R('.09'); S=C('.1',0)+C(0,1)/30
    # Positive-real-part square root.
    a=iv.sqrt(abs(S)+S.real)
    b=S.imag/a
    d=k*C(a,b)
    center=C('.09030','.00447')
    radius=R('.0026')
    z=(center+k/5)/d
    r=radius/abs(d)
    # Bound the Taylor jet of Z around z by the differential equation.
    # Maclaurin recurrence c_(n+2)=-2 c_n/(n+2), tail below 1e-40.
    h0=C(0,iv.sqrt(iv.pi));h1=-2*z
    Z0=h0+h1
    for n in range(2,174,2):
        h0*=-2*z*z/n
        h1*=-2*z*z/(n+1)
        Z0+=h0+h1
    assert abs(z)<3 and (abs(h0)+abs(h1))<R('1e-42')
    err=R(['-1e-40','1e-40'])
    p=[Z0+C(err,err)]
    p.append(-2*(1+z*p[0]))
    for n in range(1,8):
        p.append(-2*(z*p[n]+p[n-1])/(n+1))
    D0=k*k+1+(1+z*p[0])/S
    linear=abs((p[0]+z*p[1])/S)*r
    higher=sum(abs((p[j-1]+z*p[j])/S)*r**j for j in range(2,9))
    assert z.imag>R('-.5') and r<1
    # Cauchy bound using the entire Gaussian integral on a unit circle.
    ctail=4*2*iv.sqrt(iv.pi)*iv.exp(R('2.25'))/abs(S)*r**9/(1-r)
    assert abs(center)+radius<R('.094') and center.imag>radius
    # Im z_e positive. The same bound works for the equilibrium and
    # field-free electron kernels, and for a continuous interpolation.
    bmin=k*iv.sqrt(2*1836)
    perturb=R('.094')*iv.sqrt(iv.pi)/(bmin-R('.04')*iv.sqrt(iv.pi))
    print('disk test, D0 linear higher tail electron_increment',
          *[float(x.mid) for x in [abs(D0),linear,higher,ctail,perturb]])
    assert linear>abs(D0)+higher+ctail+perturb
    print('Rouche inequality passed')
certificate()

def checks():
    from scipy.integrate import quad_vec
    from scipy.optimize import brentq
    k=.09;u=-.2;nu=.04;theta=.1
    print('k=.09  theta=.1  u=-.2  nu=.04')
    print('E  model   Re omega  Im omega  Im electron at Re omega')
    for E in [.003,0.,-.001,-.003]:
        for name,mu,m in [('adiabatic',1836.,0),('proton',1836.,1),('Ar',72800.,1),('flat_e',1836.,2),('frozen_e',1836.,3)]:
            w=solve(k,E,mu,theta,u,nu,m)
            def eonly(t):
                return 1+dispersion(t,k,E,mu,theta,u,nu,m)-dispersion(t,k,E,mu,theta,u,nu,0)
            print('%+.4f %-10s %+.8f %+.8f %+.8f'%(E,name,w.real,w.imag,eonly(w.real).imag))
            if m==1:
                assert eonly(w.real).imag>0
                assert (w.imag>0)==(E<-.002 or (mu>50000 and E<0))
                assert abs(w-solve(k,E,mu,theta,u,0.,m))<2e-5
                if E==-.003:
                    # Direct orbit quadrature, with no call to wofz.
                    def integrate(a,b):
                        return quad_vec(lambda x: np.exp(1j*a*x-b*x*x/2)*np.array([1.,x]),
                                        0,np.inf,epsabs=1e-12,epsrel=1e-12)[0]
                    I,T=integrate(w+1j*nu,mu*(k*k+1j*k*E))
                    Ne=1j*k*mu*(E-1j*k)*T
                    # E - i k is the electron acceleration and the Fourier first moment.
                    electron=Ne/(1-nu*I)
                    ion=k*k*integrate(w-k*u,k*k*theta-1j*k*E)[1]
                    err=abs(k*k+ion+electron)
                    print('  direct memory integral residual',err)
                    assert err<1e-9
    print('k, Boltzmann, proton, Ar endpoint E magnitudes giving a real root')
    for k in [.05,.07,.09,.11,.13]:
        roots=[]
        for mu,m in [(1836.,0),(1836.,1),(72800.,1)]:
            def growth(e):return solve(k,-e,mu,theta,u,nu,m).imag
            roots.append(brentq(growth,0,.004))
        print(k,*['%.8f'%t for t in roots])
    print('k=.09 theta=.1 E=-.003')
    print('drift, proton forward and backward')
    for u in [0.,-.2,-.5,-.7]:
        w1,w2=(solve(.09,-.003,1836.,theta,u,nu,1,d) for d in (1,-1))
        assert w1.imag>0>w2.imag
        print(u,*['%+.7f'%x for x in [w1.real,w1.imag,w2.real,w2.imag]])
    print('local kinetic checks passed')
checks()
