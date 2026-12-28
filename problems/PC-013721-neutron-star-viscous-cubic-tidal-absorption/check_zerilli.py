#!/usr/bin/env python3
"""Independent symbolic checks for the PC-013721 sign and potential conventions."""
from functools import lru_cache
import sympy as sp

def check_geometry():
    # The factor exp(-i omega t) is suppressed. Its time derivative is z.
    t,r,th,ph = sp.symbols("t r theta phi")
    z=sp.symbols("z")
    coords = (t,r,th,ph)
    I=range(4)
    A,B,H0,H1,H2,K,W,V = (sp.Function(name)(r)
                           for name in ("A","B","H0","H1","H2","K","W","V"))
    # A=exp(Phi), B=exp(Lambda), z=-i omega.
    Y=(3*sp.cos(th)**2-1)/2
    g=sp.diag(-A,B,r**2,r**2*sp.sin(th)**2)
    gi=g.inv()
    h = -Y*sp.diag(A*H0,B*H2,r**2*K,r**2*sp.sin(th)**2*K)
    h[0,1]=h[1,0]=-z*H1*Y
    hi=-gi*h*gi
    def dd(expr,i):
        return z*expr if i==0 else expr.diff(coords[i])
    @lru_cache(None)
    def gamma(k,i,j):
        return gi[k,k]*(g[k,j].diff(coords[i])+g[k,i].diff(coords[j])
                        -g[i,j].diff(coords[k]))/2
    @lru_cache(None)
    def dgamma(k,i,j):
        base=sum(hi[k,m]*g[m,m]*gamma(m,i,j) for m in I)
        return base + gi[k,k]*(dd(h[k,j],i)+dd(h[k,i],j)-dd(h[i,j],k))/2
    def dRicci(i,j):
        part=sum(dd(dgamma(k,i,j),k)-dd(dgamma(k,i,k),j) for k in I)
        return part+sum(
          dgamma(k,k,l)*gamma(l,i,j)+gamma(k,k,l)*dgamma(l,i,j)
          -dgamma(k,j,l)*gamma(l,i,k)-gamma(k,j,l)*dgamma(l,i,k)
          for k in I for l in I)
    # r-theta has zero background and perturbed metric entry.
    curvature=sp.cancel(-2*dRicci(1,2)/Y.diff(th))
    expect=H0.diff(r)-K.diff(r)+A.diff(r)*(H0+H2)/(2*A)+(H2-H0)/r-z**2*H1/A
    assert sp.cancel(curvature-expect)==0, sp.factor(curvature-expect)
    # Check the expansion from the divergence using the same metric.
    u = sp.Matrix([1/sp.sqrt(A),0,0,0])
    du=sp.Matrix([-H0*Y/2,z*W*Y/(r*sp.sqrt(B)),-z*V*Y.diff(th)/r**2,0])/sp.sqrt(A)
    assert sp.simplify((2*u.T*g*du+u.T*h*u)[0])==0
    vol=r**2*sp.sqrt(A)*sp.sqrt(B)*sp.sin(th)
    dlogvol=sp.trace(gi*h)/2
    expansion=sum(dd(vol*(du[i]+dlogvol*u[i]),i) for i in I)/vol
    theta = (r*W.diff(r)+W)/(r**2*sp.sqrt(B))+6*V/r**2-(H2+2*K)/2
    assert sp.trigsimp(sp.expand(expansion-z*Y*theta/sp.sqrt(A)))==0
    print("PASS normalized velocity, expansion (2.7), mixed Einstein equation (2.14)")


def check_interior():
    r,L,E,p,rho,c2,w2=sp.symbols("r L E p rho c2 w2")
    # L=exp(Lambda), E=exp(-Phi), F=Phi', b=Lambda'.
    H,U,J,K,W,V,Vp,Hs,Us=sp.symbols("H U J K W V Vp Hs Us")
    pi=sp.pi
    h=p+rho
    m=r*(1-1/L)/2
    F=(L-1)/r+8*pi*r*p*L
    b=8*pi*r*rho*L-(L-1)/r
    P=4*pi*r*(p-rho)*L+(L+1)/r
    Q=L*(4*pi*(5*rho+9*p+h/c2)-6/r**2)-F**2
    # Barotropic algebraic equation from (2.13)-(2.15),(2.18).
    Kp=H/r+3*J/r**2+(F/2-1/r)*K-8*pi*h*sp.sqrt(L)*W/r
    Hp=Kp-F*H-w2*E*J
    dp=-h*(H/2+w2*E*V)
    rr=(2*w2*E*J/r-(F/2+1/r)*Kp+Hp/r+L*(2/r**2-w2*E)*K
        +L*(8*pi*p-2/r**2)*H-8*pi*L*dp)
    cJ=-(3*m+12*pi*r**3*p-w2*r**3*E/L)/r
    cK=2*r-w2*r**3*E-L/r*(m+4*pi*r**3*p)*(3*m-r+4*pi*r**3*p)
    numer=cJ*J+cK*K+4*pi*r**2*h*F*W/sp.sqrt(L)+8*pi*r**3*w2*h*E*V
    assert sp.cancel(rr*r**3/L-numer+(2*r+3*m-4*pi*r**3*rho)*H)==0
    # Stratified calculation. H,U denote H0^(2), its derivative.
    # Hs,Us,J,K,V are static fields.
    Kp2=U+F*H+E*J
    dp2=-h*(H/2+E*V)
    K2=r**2/(2*L)*((F/2+1/r)*Kp2-U/r-(8*pi*p-2/r**2)*L*H
                    +8*pi*L*dp2-2*E*J/r+L*E*K)
    src=E/(r*F)*(16*pi*r*h*L*Vp-8*pi*r*F*(1+1/c2)*h*L*V
        -2*r*L*Us-(24*pi*r**2*p*L+3*L-5)*L*Hs
        +(8*pi*r**2*p*L+L-3)*L*K+2/r*(
          64*pi**2*r**4*p**2*L**2+16*pi*r**2*p*L**2-40*pi*r**2*p*L
          -8*pi*r**2*rho*L+L**2-L+3)*J)
    rates={r:1,L:L*b,E:-F*E,p:-h*F/2,rho:-h*F/(2*c2),H:U,
           U:-P*U-Q*H+src,V:Vp,K:Us+F*Hs,
           J:L*(Hs+K-16*pi*h*V)-(F-b)*J/2}
    residual=sp.cancel(sum(K2.diff(y)*d for y,d in rates.items())-Kp2)
    assert residual==0,sp.factor(residual)
    print("PASS algebraic barotropic H0 and stratified K2, source (4.8)")

def check_zerilli():
    x, g = sp.symbols("x g", positive=True)
    # Use units r_s=1. Then d/dr=-x^2 d/dx and r^2 V_Z=U.
    f=1-x
    U=(96+48*x+36*x**2+9*x**3)/(4+3*x)**2
    q=(32+174*x+81*x**2)/(4+3*x)**2
    def L(u):
        return x**2*f*u.diff(x,2)+x*(6-7*x)*u.diff(x)-x*q*u
    def Dr(u):
        return -x**2*u.diff(x)
    u=sp.Function("u")(x)
    psi=x**2*u
    wave=Dr(f*Dr(psi))+(g**2/f-x**2*U)*psi
    assert sp.cancel(wave/x**4-L(u)-g**2*u/(x**2*f))==0
    pp=(4+6*x-3*x**3)/(x**5*(4+3*x))
    pm=-pp*sp.log(f)-(12+24*x+13*x**2)/(3*x**4*(4+3*x))
    def W(a,b):
        return x**6*f*(a*b.diff(x)-b*a.diff(x))
    assert sp.cancel(L(pp))==sp.cancel(L(pm))==0
    assert sp.cancel(W(pp,pm))==1
    assert sp.series(pm,x,0,3).removeO()==sp.Rational(1,5)+x/15+87*x**2/560
    print("PASS divergence equation, static basis and W0=1")
    # h_j=c_j+l_j log x. Build both g^2 bases directly from the ODE.
    R=sp.Rational
    q0=sp.series(q,x,0,11).removeO().expand()
    def recurrence(u0,j0):
        src=sp.series(-u0/(x**2*f),x,0,3).removeO().expand()
        c,ell={},{}
        for j in range(j0,3):
            D=j*(j+5)
            def prev(data):
                return (j-1)*(j+5)*data.get(j-1,0)+sum(
                    q0.coeff(x,j-1-k)*data[k] for k in range(j0,j))
            a=prev(c)+(2*j+4)*ell.get(j-1,0)+src.coeff(x,j)
            l=prev(ell)
            if D:
                ell[j]=R(l,D)
                c[j]=R(a-(2*j+5)*ell[j],D)
            else:
                assert l==0
                c[j]=sp.S.Zero
                ell[j]=R(a,2*j+5)
        return [c[j]+ell[j]*sp.log(x) for j in range(j0,3)]
    p2=recurrence(pp,-7)
    m2=recurrence(pm,-2)
    y=sp.log(x)
    assert p2==[-R(1,14),-R(67,168),107*y/210,
        107*y/280+R(1039,960),-321*y/1120+R(1803,1792),
        -107*y/640+R(4463,15360),321*y/2560+R(9617,20480),
        -3011*y/10240,95*y/24576+R(250181,2949120),
        -47769*y/229376-R(2887667,24084480)], p2
    assert m2==[R(1,30),R(7,60),-107*y/1050,
        -107*y/3150-R(21389,604800),-3103*y/39200-R(18253,219520)], m2
    # Only the first three powers of each series can contribute to x^0.
    P=sp.series(x**5*pp,x,0,3).removeO()/x**5
    Q=sp.series(pm,x,0,3).removeO()
    dP=sum(v*x**(k-7) for k,v in enumerate(p2[:3]))
    dQ=sum(v*x**(k-2) for k,v in enumerate(m2[:3]))
    W2=sp.expand(W(P,dQ)+W(dP,Q))
    assert all(W2.coeff(x,j)==0 for j in [-2,-1])
    w2=W2.coeff(x,0)
    assert w2==-R(21701,88200),w2
    print("PASS both sourced Laurent series through x^2 and W2 =",w2)
    # y=omega R, J02 is the cross integral divided by R^2.
    # The common overall factor in (3.19) is suppressed.
    y,C,a0,a2,J0,J02,scale=sp.symbols("y C a0 a2 J0 J02 log_mu_rs")
    eft=107*scale/105+R(67981,176400)
    g2=4*C**2*y**2
    out=y*(J0+2*y**2*J02)*(1-eft*g2)/((a0+a2*g2)**2*(1+w2*g2))
    k1=J0/a0**2
    k3=2*J02/a0**2-4*C**2*(2*a2/a0+107*scale/105+R(2731,19600))*k1
    assert sp.cancel(sp.series(out,y,0,5).removeO()-k1*y-k3*y**3)==0
    print("PASS linear-viscosity cubic expansion and exterior 2731/19600")

if __name__=="__main__":
    check_geometry()
    check_interior()
    check_zerilli()
