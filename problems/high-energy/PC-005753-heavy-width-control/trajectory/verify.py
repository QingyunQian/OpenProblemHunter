import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2
J=np.array([[1,.5],[1,-.5]])
data=np.array([[.6703,.0657],[.6639,.0778],[1/1.5113-.0056,.0845]])
sd=np.array([[np.hypot(.0014,.0018),np.hypot(.0043,.0037)],[.0032,.0046],[np.sqrt(2*.0014**2+(.0027/1.5113**2)**2),np.hypot(.0044,.0024)]])
tau=np.array([1.437,1.641,1.527])
dt=np.array([.014,.013,.011])
def lifetimes(z):
    l,h=z
    return np.array([1/l,1/h,(l**-2+h**-2)/(1/l+1/h)])
def trial(rho,show=False):
    cov=np.array([J@np.diag(s)@np.array([[1,r],[r,1]])@np.diag(s)@J.T for s,r in zip(sd,[-.259,-.20,rho])])
    W=np.linalg.inv(np.linalg.cholesky(cov))
    if show:
        print('L H',data@J.T,'errors',np.sqrt(cov.diagonal(axis1=1,axis2=2)))
        print("times",np.array([lifetimes(z) for z in data@J.T]))
    def fit(d,anchor=True):
        def fun(p):
            z=p[:2]
            x=z-data@J.T
            if d is not None:x=x+p[2:,None]*d
            a=(W@x[:,:,None]).ravel()
            return np.r_[a,(lifetimes(z)-tau)/dt] if anchor else a
        out=least_squares(fun,[.7,.61]+[0]*3*(d is not None))
        if show:
            print(d,2*out.cost,out.x,np.sqrt(np.linalg.inv(out.jac.T@out.jac).diagonal()))
            if d is not None:print('relative efficiency change at 4 ps',np.expm1(-4*out.x[2:]))
        return 2*out.cost
    return [fit(d) for d in (None,[1,1],[1,0],[0,1])]
for r in [-.8,-.5,-.3,0,.5,.8]:print(r,trial(r,r==-.3))
# The independent-lifetime fit does not include any of the three angular inputs
fit=least_squares(lambda z:(lifetimes(z)-tau)/dt,[.7,.61])
V=np.linalg.inv(fit.jac.T@fit.jac)
print('lifetime-only',fit.x,V,'chi2',2*fit.cost)
for r in [-.8,-.3,0,.8]:
    for x,q,s in zip(data,[-.259,-.2,r],sd):
        v=J@np.diag(s)@np.array([[1,q],[q,1]])@np.diag(s)@J.T
        z=J@x-fit.x
        print('pull L,H and chi2',r,z/np.sqrt(np.diag(v+V)),z@np.linalg.solve(v+V,z))
print('lower bound on ATLAS-LHCb H separation from Cauchy alone')
print((J@(data[0]-data[2]))[1]/np.sqrt(np.sum((sd[[0,2]]@np.array([1,.5]))**2)))
