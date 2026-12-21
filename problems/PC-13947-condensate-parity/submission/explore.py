import numpy as np
from scipy.optimize import minimize_scalar,brentq
def corr(N,l,u):
 e=1-l/N
 h=e*e*np.cos(u/N)-(1-e)**2
 d=(2*e-1)**2
 a=h+np.emath.sqrt(h*h-d)
 b=h-np.emath.sqrt(h*h-d)
 return ((a**(N+1)-b**(N+1))/(a-b)/(N+1)).real
s=lambda N,l,u:3*corr(N,l,u)-corr(N,l,3*u)
for N in [10,100,1000,10000]:
 opt=minimize_scalar(lambda u:-s(N,0,u),bounds=(.5,1.6),method='bounded')
 print(N,-opt.fun,opt.x,brentq(lambda l:s(N,l,1.05)-2,0,.2),s(N,.05,1.05))
