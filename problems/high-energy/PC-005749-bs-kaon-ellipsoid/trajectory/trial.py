import numpy as np
from scipy.optimize import minimize_scalar,brentq
from scipy.stats import chi2
b=np.array([1.65,3.24])
y=np.array([3.27,4.63])
u=np.array([.29,.32])
t=np.array([.08,.21])
s=np.array([.07,.17])
h=np.array([.03,.06])
F=9.14
cov=(.57**2-u@u)/2
print('cov_corr',cov,cov/np.prod(u))
W=np.diag(u*u)+np.array([[0,cov],[cov,0]])
print('eigs',np.linalg.eigvalsh(W))
z=y/y.sum()
p=np.array([z[1],-z[0]])/y.sum()
print('low share',z[0],np.sqrt(p@W@p))
print('ratios',np.sqrt(.001*F*b/y))
def fit(r,cov=cov):
    R=np.diag(t*t+s*s)+np.outer(h,h)+r*np.prod(t) *np.array([[0,1],[1,0]])+r*np.prod(s)*np.array([[0,1],[1,0]])
    def f(a):
        x=b-a*y
        v=R+a*a*(np.diag(u*u)+np.array([[0,cov],[cov,0]]))
        return x@np.linalg.solve(v,x)
    a=minimize_scalar(f,bounds=(0,2),method='bounded',options={'xatol':1e-11}).x
    print(r,cov,a,np.sqrt(.001*F*a),f(a),chi2.sf(f(a),1),chi2.sf(f(a),2))
for r in [-1,-.5,0,.5,1]:
    fit(r)
