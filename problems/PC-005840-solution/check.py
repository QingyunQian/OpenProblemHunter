# SPDX-License-Identifier: Apache-2.0
"""PC-5840. Exact checks of the geometric formulas and the moment data."""
import sympy as s
from itertools import product

u,v,x,y = X = s.symbols("u v x y", real=True)
a,b,c = [s.Function(k)(u) for k in ("a","b","c")]
t,z,T,Z = s.symbols("t z T Z", real=True)


def check_ricci():
    # General Rosen wave. The independent transverse entries are a,b,c.
    h = s.Matrix([[a,c],[c,b]])
    g = s.diag(s.Matrix([[0,-1],[-1,0]]),h)
    gi = g.inv()
    I = range(4)
    Gamma = {(i,j,k):s.cancel(sum(gi[i,l]*(g[l,k].diff(X[j])+g[j,l].diff(X[k])
                                            -g[j,k].diff(X[l]))/2 for l in I))
             for i,j,k in product(I,repeat=3)}
    for j,k in product(I,repeat=2):
        assert Gamma[0,j,k]==0
        R = sum(Gamma[i,j,k].diff(X[i])-Gamma[i,j,i].diff(X[k])
                +sum(Gamma[i,i,l]*Gamma[l,j,k]-Gamma[i,k,l]*Gamma[l,j,i] for l in I)
                for i in I)
        if j==k==0:
            loga = s.diff(h.det(),u)/(4*h.det())
            B = h.inv()*h.diff(u)-2*loga*s.eye(2)
            assert s.cancel(R+2*(loga.diff(u)+loga**2)+s.trace(B*B)/4)==0
        else:
            assert R==0
    print('General two-polarization Ricci and parallel null form OK')


def check_world():
    # H = h^{-1}, J = integral of H from the other endpoint to u.
    hs,js = s.symbols("h0:3"),s.symbols("k0:3")
    H,J = (s.Matrix([[p[0],p[1]],[p[1],p[2]]]) for p in (hs,js))
    r = s.Matrix([x,y])
    sigma = -u*v+u*(r.T*J.inv()*r)[0]/2
    def du(w):
        return w.diff(u)+sum(h*w.diff(j) for h,j in zip(hs,js))
    grad = s.Matrix([sigma.diff(r0) for r0 in r])
    assert s.cancel(-2*du(sigma)*sigma.diff(v)+(grad.T*H*grad)[0]-2*sigma)==0
    l = s.Symbol("dlogarea")
    # l = d log sqrt(det h)/du, and U is the square root of van Vleck.
    dlogU = 1/u-l/2-du(J.det())/(2*J.det())
    box = -2*du(sigma.diff(v))-l*sigma.diff(v)+s.trace(H*s.hessian(sigma,r))
    assert s.cancel(box-4-2*sigma.diff(v)*dlogU)==0
    print('World-function eikonal and transport identities OK')


def Tjet(expr,p,q,i,j):
    return expr.diff(t,p).diff(T,q).diff(Z,j).diff(z,i).subs({T:t,Z:z},simultaneous=True)


def check_hierarchy():
    # Check the two index actions on an arbitrary polynomial and on a null kernel.
    w = (t**2+T*z-Z+t*T+1)**4
    S = lambda f,m:Tjet(f,0,0,0,m)
    op = lambda f,r: (r**2+2)*f.diff(r,2)+r*f.diff(r)
    for m in range(6):
        for f in (w,w.diff(t),w.diff(T)):
            D = S(f,m).diff(z)-S(f,m+1)
            DD = S(f,m).diff(z,2)-2*S(f,m+1).diff(z)+S(f,m+2)
            assert s.expand(S(op(f,z),m)-(z*z+2)*DD-z*D)==0
            got = sum(s.binomial(m,k)*(s.diff(z*z+2,z,k)*S(f,m+2-k)
                                       +s.diff(z,z,k)*S(f,m+1-k))
                      for k in range(min(m,2)+1))
            assert s.expand(S(op(f,Z),m)-got)==0
            assert s.expand(S(f,m).diff(t)-S(f.diff(t),m)-S(f.diff(T),m))==0
    print('First and second jet actions, Leibniz and time shifts OK')


def check_data():
    n = 16
    K = s.exp(u*v)/20
    M = {(i,j):K.diff(u,i).diff(v,j).subs(v,u) for i in range(7) for j in range(7)}
    for i,j in product(range(6),repeat=2):
        w = M[i,j]
        assert s.expand(w.diff(u)-M[i+1,j]-M[i,j+1])==0
        assert w.subs(u,0)==(s.factorial(i)/20 if i==j else 0)
    k = M[0,0]
    R = (M[1,1]-k.diff(u,2)/6)/(1-k/6)
    assert s.simplify(R-(2+u**2)*s.exp(u*u)/(60-s.exp(u*u)/2))==0
    I = R.diff(u)**2/R**3
    assert I.subs(u,0)==0 and s.simplify(I.diff(u,2).subs(u,0))>0
    # Solve a'' + V a = 0 in ordinary series. Check against the uneliminated equation.
    shear = u*u/5
    V = s.series(shear.diff(u)**2+R/2,u,0,n-1).removeO()
    h = [s.Integer(1),s.Integer(0)]
    for j in range(n-1):
        h.append(-sum(V.coeff(u,i)*h[j-i] for i in range(j+1))/((j+2)*(j+1)))
    A = sum(v*u**i for i,v in enumerate(h))
    Rtimes = -2*(A.diff(u,2)+A*shear.diff(u)**2)
    residual = (1-k/6)*Rtimes-A*(M[1,1]-k.diff(u,2)/6)
    assert s.series(residual,u,0,n-1).removeO().expand()==0
    assert h[2]==-s.Rational(1,119)
    print('Jet seed and nonminimal stress equation through order',n-2,'OK')
    print('a through order 6:',sum(v*u**i for i,v in enumerate(h[:7])))
    print('R_uu(0), I second derivative:',R.subs(u,0),s.simplify(I.diff(u,2).subs(u,0)))


if __name__=='__main__':
    check_ricci()
    check_world()
    check_hierarchy()
    check_data()
    from pathlib import Path
    import runpy
    root = Path(__file__).resolve().parent
    runpy.run_path(str(root/'liftcheck.py'),run_name='__main__')
    runpy.run_path(str(root/'conformal.py'),run_name='__main__')
