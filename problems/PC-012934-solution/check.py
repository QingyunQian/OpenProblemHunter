# SPDX-License-Identifier: Apache-2.0
"""Exact local check of the weighted divergence identity from Christoffel symbols."""
import sympy as s
r,y,z=s.symbols('r y z')
X=[r,y,z]
Y=[y,z]
def ev(expr):
    return expr.subs({r:0,y:0,z:0})
def test(n,j):
    t=y+j*z+y*z
    G=s.Matrix([[1,t],[t,1+t*t]])  # det=1
    F=j*y-z+2*y*z
    q=2*y+j*z+y*y-z*z
    L=s.exp(F+q)
    B=j*z+y+z*y+z**2+y**3-y*z**2
    v=L*s.exp(-n*F)*s.Matrix([B.diff(z),-B.diff(y)])
    E=s.eye(3)
    E[1:,0]=v
    h=E.T*s.diag(L**2,G)*E
    p=ev(h)
    inv=p.inv()
    dh=[ev(h.diff(a)) for a in X]
    ddh=[[ev(h.diff(a,b)) for b in X] for a in X]
    def C(a,b,c):
        return (dh[b][a,c]+dh[c][a,b]-dh[a][b,c])/2
    def dC(a,b,c,k):
        return (ddh[b][k][a,c]+ddh[c][k][a,b]-ddh[a][k][b,c])/2
    R=range(3)
    d_inv=[-inv*T*inv for T in dh]
    def gam(a,b,c):
        return sum(inv[a,l]*C(l,b,c) for l in R)
    def dgam(a,b,c,k):
        return sum(d_inv[k][a,l]*C(l,b,c)+inv[a,l]*dC(l,b,c,k) for l in R)
    def Ric(i,k):
        return sum(dgam(a,i,k,a)-dgam(a,i,a,k)+
                   sum(gam(a,a,b)*gam(b,i,k)-gam(a,k,b)*gam(b,i,a) for b in R)
                   for a in R)
    f=r+F
    df=s.Matrix([ev(f.diff(a)) for a in X])
    H=s.Matrix(3,3,lambda i,k:ev(f.diff(X[i],X[k]))-sum(gam(a,i,k)*df[a] for a in R))
    M=s.Matrix(3,3,Ric)-n*H-n*df*df.T+s.trace(inv*(H+n*df*df.T))*p
    nu=ev(s.Matrix([1,-v[0],-v[1]])/L)
    assert (nu.T*p*nu)[0]==1
    lhs=(nu.T*M*nu)[0]
    w=s.exp(n*F-s.Rational(n,n-1)*q)
    Ginv=G.inv()
    def grad(a):return Ginv*s.Matrix([a.diff(i) for i in Y])
    def div(a):return sum(a[i].diff(Y[i]) for i in range(2))
    Jac=v.jacobian(Y)
    K=-(sum((v[i]*G.diff(Y[i]) for i in range(2)),s.zeros(2))+Jac.T*G+G*Jac)/(2*L)
    tr=s.trace(Ginv*K)
    u=(1-(v.T*G*grad(F))[0])/L
    flux=w*(v*(tr+(n-1)*u)-L*grad(q))
    rhs=ev(div(flux)/(w*L))-s.trace(ev(Ginv*K)**2)-ev(tr)**2/(n-1)
    rhs-=s.Rational(n,n-1)*ev((grad(q).T*G*grad(q))[0])
    assert ev(div(s.exp(n*F)*v/L))==0
    assert lhs==rhs,(lhs,rhs)
    print('n',n,'sample',j,'null Ricci',lhs,'identity exact')
for n,j in [(2,1),(3,-2),(4,3),(7,2)]:
    test(n,j)
