import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from math import comb,sqrt
from scipy.special import eval_genlaguerre,gammaln
for d in (4,6):
    x,w=np.polynomial.legendre.leggauss(d+1)
    nodes=[(a,2*np.pi*j/(d+1),v/(2*(d+1))) for a,v in zip(x,w)for j in range(d+1)]
    def sample(D,x,p):
        return np.array([sqrt(comb(D,k)*((1+x)/2)**(D-k)*((1-x)/2)**k)*np.exp(1j*p*k)for k in range(D+1)])
    V=np.array([np.sqrt((d+1)*v)*sample(d,a,p)for a,p,v in nodes])
    assert np.linalg.norm(V.conj().T@V-np.eye(d+1))<1.e-12
    T=np.array([((d+1)*v)**1.5*sample(3*d,a,p)for a,p,v in nodes])
    k=np.linalg.eigvalsh(T.conj().T@T)
    assert k[0]>0
    # conservatively round down projected gaps
    c=k[0]*(.95 if d==4 else .76)
    # F=20*Nout + W3 >= 10*Nout + 1/3*P W3 P
    print('flux',d,'sites',len(nodes),'frame extremes',k[[0,-1]],'F gap lower',c/3)
    if d==4:
        print('filter duration for conditional error probability below 1e-3',np.log(1/(.167*.001))/(c/3))
        print('Hamiltonian gap lower in U3 units at detuning 10',c/(1/.88+20/5))
# calibrate a linear ladder via odd quadrature couplers
N=60
def disp(q):
    i,j=np.indices((N,N));u=np.minimum(i,j);v=np.maximum(i,j)
    return (1j**(v-u))*q**(v-u)*np.exp(-.5*q*q+.5*(gammaln(u+1)-gammaln(v+1)))*eval_genlaguerre(u,v-u,q*q)
H=np.diag(np.arange(N))+.3*disp(.35).real-.0226430444463*disp(.7).real
e,v=np.linalg.eigh(H)
for j in range(1,7):
    if v[:,j-1]@np.diag(np.sqrt(np.arange(1,N)),1)@v[:,j]<0:v[:,j]*=-1
s=[.15,.6,1.,1.4,1.85,2.4]
M=np.stack([np.diag(v.T@disp(a).imag@v,1)[:6]/np.sqrt(np.arange(1,7)) for a in s],axis=1)
c=np.linalg.solve(M,np.ones(6))
assert np.max(abs(M@c-1))<1e-12
print('sine ladder condition number',np.linalg.cond(M),'coefficients',c)
