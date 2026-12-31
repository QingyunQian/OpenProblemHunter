import numpy as np
import njl as j
from njl import basis, T, sy, grad, root, mass, grid, s, pi
from itertools import combinations

def generators():
    for a,b in combinations(range(3),2):
        for z in (.5,.5j):
            C=np.zeros((3,3),complex)
            C[a,b]=z
            C[b,a]=z.conjugate()
            yield np.kron(C,np.eye(3))
def offdiag(x):
    H=basis(x,100)
    E,V=np.linalg.eigh(H+np.r_[j.p,-j.p][:,None,None]*sy)
    A=E[:,:,None];B=E[:,None,:]
    d=A-B
    t=np.tanh(A/(2*T))
    y=(t-np.tanh(B/(2*T)))/np.where(abs(d)>1.e-7,d,1)
    y=np.where(abs(d)>1.e-7,y,(1-t*t)/(2*T))
    c=[]
    for X in generators():
        J=np.block([[-X,X*0],[X*0,X.T]])
        H=V.transpose(0,2,1)@J@V
        c.append(-.5*np.einsum('i,ijk,ijk',np.r_[j.w,j.w],abs(H)**2,y))
    return c
def diagnostic(x,d):
    H=np.array([(grad(x+u,100)-grad(x-u,100))*s/(2*d) for u in np.eye(6)*d])
    return np.linalg.eigvalsh((H+H.T)*.5)
def energy_m1(x,h):
    # spin parallel and antiparallel to p. Source sigma_z expressed in this basis.
    X=next(generators()).real
    J=np.kron(np.eye(2),X)
    D=basis(x,100)
    H=np.kron(np.eye(2),D)+j.p[:,None,None]*np.kron(np.diag([1.,-1.]),sy)
    accum=0.
    for u,a in zip(*np.polynomial.legendre.leggauss(4)):
        r=np.sqrt(1-u*u)
        V=np.kron([[u,r],[r,-u]],J)
        def val(amp):
            E=np.linalg.eigvalsh(H-amp*V)
            return (-T*np.logaddexp(E/(2*T),-E/(2*T))).sum(axis=1)
        accum+=a/2*j.w.dot((val(h)-val(0))+(val(-h)-val(0)))/h**2
    return (accum+800.**2/(2*pi**2))*3/s
x=np.array([3.56,19.23,26.45,26.49,-8.12,-5.26])
np.set_printoptions(precision=11)
for n in (72,144,288):
    grid(n)
    r=root(grad,x,args=(100,),tol=1.e-11)
    x=r.x
    err=np.linalg.norm(grad(x,100))*s
    m=mass(x,100)
    print("panels",n,"K",j.K,"x",x,"residual",err,"mass",3*m,"curvature",m*s)
    off=offdiag(x)
    print("offdiag",off)
    assert m*s< -380 and max(off)<-500 and err<1e-5
    for step in [.001,.0001]:
        eig=diagnostic(x,step)
        print("step",step,eig)
        assert min(abs(eig))>550
    if n==72:
        print('zero stress mass',3*mass([25,25,25,0,0,0],0))
        for h in [.1,.05]:
            a=energy_m1(x,h)
            print('finite difference',h,a,flush=True)
            assert abs(a-3*m)<.001
print("third derivative estimate",72*3**3*800**3/(6*pi**2)*7*1.203/(4*pi**3*T**2))


center=np.array([3.56080286473,19.22831990717,26.45412916730,26.49267342094,-8.12110556357,-5.26352079081])
for n in (144,288,480):
    grid(n)
    j.K=350347.3177344452
    residual=np.linalg.norm(grad(center,100))*s
    m=mass(center,100)*s
    b=min(abs(diagnostic(center,.0001)))
    off=min(abs(np.array(offdiag(center))))
    nu=500+center[3:]@j.q-np.tile([0,0,50],3)
    mismatch=abs(nu[7]-nu[5])/2
    print('fixed center',n,residual,m,b,off,'bd-gs mismatch',mismatch)
    assert residual<1.e-5 and m< -350 and min(b,off)>500 and mismatch>center[0]
# Exact arithmetic on the assumed bounds in the ball argument.
from fractions import Fraction as F
rho=F(1,10**8)
r=3*rho
C=5*10**9
a=350
b=500
e=F(1,10**5)
q=159
assert C**2*(rho**2+r**2)<q**2
assert e+C*(rho**2+r**2)/2<b*r
assert q<b and -a+q+F(q*q,b-q)<-116
print('map radius',float((e+C*(rho**2+r**2)/2)/b),'curvature upper',float(-a+q+F(q*q,b-q)))
