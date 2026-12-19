cat > scout.py <<'PY'
import numpy as np
from scipy.optimize import minimize
from numpy.polynomial.legendre import leggauss
from scipy.special import factorial
n=np.arange(14)
q=np.sqrt(3)/2*0.5**n
def T(a):
 x=a*a;v=np.exp(-x)*x**n/factorial(n);w=(n*(n-1)-2*n*x+x*x)/(2**.5*x)
 return np.array([v,v*(n-x)**2/x,v*w**2,v*w]).T
def M(b,B):
 def v(u):return 1/(1+u*u)
 def m(u):return 4*v(u)/np.pi
 def A(u):return v(u)**.5*(.8+.4*b*u*v(u)-b*b*u*u*(u*u-2)*v(u)**2/20)
 def D(u):return m(u)*(.8+.8*b*u*v(u)-b*b*(1-2*v(u)-8*u*u*v(u)**2)/20)
 k=b/10/2**.5
 X=np.array([[.64+.16*b*b+.01*b**4,.4*A(B),.1*A(2*B),k*D(B)],[0,.16,.04*v(B)**.5,.4*k*m(0)],[0,0,.01,.1*k*m(B)],[0,0,0,4*k*k]])
 return X+np.triu(X,1).T
u,v=leggauss(22)
theta=np.pi/4*(u+1)
def part(b,B,R):
 t=(u[:,None]+1)*R/2
 w=(np.exp(-t)*v[:,None]*R/2*v/2).flatten()
 z=t*np.sin(theta)
 e=np.exp(1j*B*z)
 c=.8+.4j*b*z-b*b/20*(z*z-2*t+1)
 f=np.array([c,.4*e,.1*e**2,(b/10/2**.5)*2*t*np.cos(theta)*e]).reshape(4,-1)
 return ((f*w)@f.conj().T).real
def calc(p,b):
 if len(p)==2:a,B=p; U=T(a);rho=U@M(b,B)@U.T
 else:
  a,B,a2,B2,R=p
  U=T(a);V=T(a2)
  rho=U@part(b,B,R)@U.T+V@(M(b,B2)-part(b,B2,R))@V.T
 return np.linalg.eigvalsh(np.outer(q,q)-rho/(.9+.1*b*b)**2)[-1]
print(calc([.23,.11],1/3),np.sqrt(47/1728))
for b in [.35,.4,.45,.5,.55,.6,.7,.8,1.]:
 for p in ([.23,.1],[.2,.14,.29,.1,2.]):
  r=minimize(calc,p,args=(b,),method='BFGS',tol=1e-9)
  print(b,(.9+.1*b*b)**2,r.fun,r.x)
PY
python3 -B scout.py
