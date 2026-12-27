import numpy as np
from scipy.linalg import solve_continuous_lyapunov as lyap
from scipy.integrate import solve_ivp
from scipy.special import ndtr
from scipy.optimize import minimize_scalar
from math import sqrt,pi,exp
g=.35
def parts(tau,k=.08,F=.25,G=.04):
    M=np.array([[0.,1,0,0,0],[-1-g*g,-G,g,0,F],[0,0,0,1,0],[g,0,-1,-k,0],[0,0,0,0,-1/tau]])
    return M,np.diag([0.,2*G,0,2*k,2/tau])
def steady(*a):
    M,D=parts(*a)
    return lyap(M,-D)
def rate(C,f=1.,B=8):
    V=f*C[0,0]+1-f
    H=f*C[1,1]+1-f
    R=f*C[0,1]
    b=sqrt(2*B)
    u=b*R/V
    s=sqrt(H-R*R/V)
    return exp(B-B/V)/sqrt(V)*(s*exp(-.5*(u/s)**2)+sqrt(2*pi)*u*ndtr(u/s))
def aged(tau,age,F=.25,k=.08,scale=1000.,tol=2e-9):
    # thermal initial system, independent electronics
    C=steady(1,k,0.)
    def rhs(t,w):
        M,D=parts(tau*(1+(age+t)/scale),k,F)
        X=w.reshape(5,5)
        return (M@X+X@M.T+D).ravel()
    u=solve_ivp(rhs,[0.,160.],C.ravel(),method='DOP853',rtol=tol,atol=tol*.01)
    if not u.success:raise ValueError('integration')
    return u.y[:,-1].reshape(5,5)
np.set_printoptions(precision=6)
for k in [.02,.08,.32]:
    for F in [.1,.25,.4]:
        peak=minimize_scalar(lambda t:-rate(steady(exp(t),k,F)),bounds=(-8,8),method='bounded')
        C=steady(exp(peak.x),k,F)
        if abs(rate(steady(1,k,0.))-1)>1.e-10: raise ValueError('equilibrium')
        print('k,F,tau,ratio,variances,diluted',k,F,*np.round([exp(peak.x),-peak.fun,C[0,0],C[1,1],rate(C,.01)],6))
        if k==.08 and F==.25:
            M,D=parts(exp(peak.x),k,F)
            for i in [1,3,4]:
                d=np.zeros_like(D);d[i,i]=D[i,i]
                print(i,lyap(M,-d).diagonal()[:2])
            print('limits',*[rate(steady(t,k,F)) for t in [1.e-7,1.e5]])
for age in (0,1000,5000,20000,100000):
    C=aged(.2,age)
    d=np.linalg.norm(aged(.2,age,tol=1.e-10)-C)
    if d>2.e-7 or min(np.linalg.eigvalsh(C))<0:raise ValueError('covariance')
    print('age,ratio,quasi,err',age,rate(C),rate(steady(.2*(1+(age+160)/1000))),d)
