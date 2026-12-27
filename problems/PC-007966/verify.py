import numpy as np
# arbitrary noncentral matrices and a noncommuting angular coefficient
z=np.array([[1,0],[0,-1]],complex)
x=np.array([[0,1],[1,0]],complex)
a=z+.1*x
b=.2*z-x+.4*np.eye(2)
r=.27*z+x
w,V=np.linalg.eigh(r)

p=V.conj().T@a@V
q=V.conj().T@b@V
u=(w[:,None]+w[None,:])/2
normal=lambda a,b:np.trace(a@a+b@b).real
err=abs(normal(p*np.cos(u)-q*np.sin(u),q*np.cos(u)+p*np.sin(u))-normal(a,b))
print('full matrix invariant error',err)
if err>1e-12:raise ValueError('norm')
for h in [.08,.04,.02,.01]:
    t=np.linspace(0,np.pi/2,241)
    f=lambda x:.5*np.sin(2*x)
    inc=np.array([.5*e*h*(f(t)+f(t-e*h*f(t))) for e in [-1,1]])
    d=np.sin(t+inc)**2-np.sin(t)**2
    drift=max(abs(d.mean(axis=0)))/h**2
    var=max(abs((d*d).mean(axis=0)/h**2-4*f(t)**4))
    print('noise scale',h,'residual drift and covariance',drift,var)
    if max(drift,var)>h*h:raise ValueError('generator')
