import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
M=10**6
J=4
B,s,k,e,v=10,.001,.1,.9,.0001
d=(B+1)/(B+1+k*s)
g=e*k*s*(1+s)/(B+1+k*s)
n=e*s+v-g
r=.01
a=d*M*(1-J*r)
eps=J*(np.exp(-M*r*r/2)+np.exp(-M*(r-np.log1p(r))))+6*np.exp(-M*r*r/(1+r))
z=.12
bound=eps+3*(n/(1+n))**2+np.exp(-g*a*(1-z)/(1+n*(1-z)))/z
mu=np.sqrt(2*1250000*k*s/(B+.5))
P=quad(lambda x:np.exp(-x*x/2)/np.sqrt(2*np.pi)*ndtr(x+mu)**3,-12,12)[0]
print('conservative quantum bound, coherent homodyne error',bound,1-P)
assert bound<.01
Z=np.random.default_rng(1421).normal(size=(30,J,2))@[1,1j]
G=Z.conj().T@Z
a=np.linalg.eigvalsh(G)[0]
W=np.linalg.solve(G,Z.conj().T)*np.sqrt(a)
assert np.allclose(W@Z,np.eye(J)*np.sqrt(a)) and np.linalg.norm(W,2)<1+1e-10
M=10**8
s=.00001
r=.001
g=e*k*s*(1+s)/(B+1+k*s)
n=e*s+v-g
a=(B+1)/(B+1+k*s)*M*(1-4*r)
eps=4*(np.exp(-M*r*r/2)+np.exp(-M*(r-np.log1p(r))))+6*np.exp(-M*r*r/(1+r))
second=eps+3*n/(1+n)+np.exp(-g*a/(1+n))
print('equal-energy wide-band design',second,1-P)
assert second<.00064<1-P
