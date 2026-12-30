import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq
from scipy.stats import norm
p=np.array([.370,-.68,.55,2.11,.234,.135,.20])
s=np.array([.021,.10,.48,.83,.010,.086,.35])
C=np.eye(7)
C[np.triu_indices(7,1)]=[.2781,-.3169,-.3576,.6130,.3421,.2826,
 .3672,.1117,.4733,.8487,.8141,.8195,.3323,.6614,.6838,.2350,.4482,.4877,.6544,.5189,.9440]
C=(C+C.T-np.eye(7))*np.outer(s,s)
print("eigenvalues",np.linalg.eigvalsh(C))
L=np.linalg.cholesky(C)
M=5.36688
m=.493677
tp=(5.27931+.1349766)**2
tm=(M-m)**2
t0=tp-np.sqrt(tp*(tp-tm))
def z(q):
    return (np.sqrt(tp-q)-np.sqrt(tp-t0))/(np.sqrt(tp-q)+np.sqrt(tp-t0))
def vec(q):
    w=z(q)
    return np.array([1,w+w**4/4,w*w-w**4/2,w**3+.75*w**4,0,0,0])/(1-q/5.3251**2)
def sc(q):
    def row(w):
        return np.array([0,0,0,0,1,w,w*w])
    return (row(z(q))+(z(q)/z(0))**3*(vec(0)-row(z(0))))/(1-q/5.68**2)
assert np.allclose(sc(0),vec(0))
for q in [0,3.5,7,14,21,tm]:
    print("q2,+,sd,0,sd",q,*(z0 for row in (vec(q),sc(q)) for z0 in (row@p,np.linalg.norm(row@L))))
mu=.105658**2
def mat(q):
    k=np.sqrt((tm-q)*((M+m)**2-q))/(2*M)
    r=mu/q
    coeff=1.1663787e-5**2/(24*np.pi**3)/6.582119569e-13
    return coeff*k*(1-r)**2*((1+r/2)*k*k*np.outer(vec(q),vec(q))+3*r/8*((M*M-m*m)/M)**2*np.outer(sc(q),sc(q)))
A,B=[quad_vec(mat,a,b,epsrel=1e-10)[0] for a,b in [(mu,7),(7,tm)]]
def moments(X):
    a=np.array([p@a@p for a in X])
    mean=a+np.array([np.trace(c@C) for c in X])
    co=np.array([[4*p@c@C@d@p+2*np.trace(c@C@d@C) for c in X] for d in X])
    print('integrals central,means,cov',a,mean,co)
    return a,co
x,W=moments([A,B])
b=np.array([1.65,3.24])
print('q ratio',np.sqrt(.001*9.14*b/x))
# Closest displacement matching central measured shape
H=L.T@(A*b[1]-B*b[0])@L
g=L.T@(A*b[1]-B*b[0])@p
def arg(t):
    return np.linalg.solve(np.eye(7)+t*H,-t*g)
def fun(t):
    r=p+L@arg(t)
    return r@(A*b[1]-B*b[0])@r
e=np.linalg.eigvalsh(H)
print('H eigs',e)
t=brentq(fun,-.999/e[-1],-.999/e[0])
opt=p+L@arg(t)
print('t, min norm, min dual eigenvalue',t,np.linalg.norm(arg(t)),np.min(1+t*e))
print('best',opt, 'residual',fun(t),'common',np.sqrt(.001*9.14*b[0]/(opt@A@opt)))
assert abs(fun(t))<1e-8 and np.min(1+t*e)>0
from scipy.optimize import least_squares
from scipy.special import roots_legendre
for start,stop,Q in [(mu,7,A),(7,tm,B)]:
    g0,w0=roots_legendre(256)
    q0=(g0+1)*(stop-start)/2+start
    Z=sum(w*mat(q) for w,q in zip(w0,q0))*(stop-start)/2
    print("independent quadrature diff",np.max(abs(Q-Z)))
    assert np.max(abs(Q-Z))<1e-6
def profile(rho):
    D=np.diag([.08**2+.07**2,.21**2+.17**2])+np.outer([.03,.06],[.03,.06])
    D[0,1]=D[1,0]=D[0,1]+rho*(.08*.21+.07*.17)
    F=np.linalg.cholesky(D)
    def res(u,v):
        q=p+L@u[:7]
        d=9.14+.35*u[7]
        r=1000*v**2/d*np.array([q@A@q,q@B@q])
        return np.r_[u,np.linalg.solve(F,b-r)]
    x0=np.r_[arg(t),0,.0889]
    a=least_squares(lambda x:res(x[:-1],x[-1]),x0,bounds=([-6]*8+[.03],[6]*8+[.18]),ftol=1e-13)
    def scan(v):
        return 2*least_squares(lambda u:res(u,v),a.x[:-1],ftol=1e-12).cost-2*a.cost-1
    print("rho, local fit, penalty, Delta1 limits",rho,a.x[-1],2*a.cost,brentq(scan,.05,a.x[-1]),brentq(scan,a.x[-1],.14))
    assert 2*a.cost<arg(t)@arg(t)+1e-7
for rho in [-1,-.5,0,.5,1]:profile(rho)
print("joint LCSR+LQCD sensitivity under SD interpretation only")
W2=np.array([[.29**2,(.57**2-.29**2-.32**2)/2],[.0692,.32**2]])
K=np.array([3.27,4.63])
print("rate cov",W2)
for rho in [-1,0,1]:
    D=np.diag([.08**2+.07**2,.21**2+.17**2])+np.outer([.03,.06],[.03,.06])
    D[0,1]=D[1,0]=D[0,1]+rho*(.08*.21+.07*.17)
    g1=np.array([1,-1])/b
    g2=np.array([1,-1])/K
    print(rho,np.log((b[1]/b[0])/(K[1]/K[0]))/np.sqrt(g1@D@g1+g2@W2@g2))
