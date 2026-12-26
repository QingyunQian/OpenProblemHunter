# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from scipy.integrate import quad
p=(1+np.sqrt(5))/2
e=.75
rho=e/p
t0=4*rho/np.sqrt(5)
b=.7

def phi(x):
    return (1+10*(x-t0))*np.maximum(1-(np.maximum(abs(x-t0)-.04,0)/.04)**2,0)**2

def diag(y):
    return y**2
def hop(y):
    z=1-e+(p-1)*y
    return 2*b*b/p*y*z*(y-z)

def limit(f,tau):
    return quad(lambda y:phi(t0+rho*tau*(f(y+.25)-f(y))),0,rho-.25,epsabs=1e-12)[0]/rho

def statistic(E,N):
    W=np.sqrt(N)/3
    x=np.sort(E[abs(E-e*N)<W])
    a=np.sqrt(315/256)*np.maximum(1-((x-e*N)/W)**2,0)**2
    s=0.
    for k in range(1,len(x)):
        t=(x[k:]-x[:-k])*rho*N
        if t.min()>t0+.08: break
        s+=np.sum(a[k:]*a[:-k]*phi(t))
    return s/(rho*N*W)

def run(N):
    E=[[] for _ in range(5)]
    for x in range(N+1):
        for c in range(min(2,N-x+1)):
            y=np.arange(c,N-x+1,2,dtype=float)
            z=N-x-y
            d=x+p*y
            v=y*(y-1)/N
            d2=b*b/(2*p*N*N)*(y*(y-1)*(z+1)*(z+2)-z*(z-1)*(y+1)*(y+2))
            h=b*np.sqrt((y+1)*(y+2)*z*(z-1))/N
            g=.15/N**2
            a=.4/N
            F=[d,d+g*v,eigvalsh_tridiagonal(d+g*v,g*h[:-1],lapack_driver='sterf'),
                d+a*a*d2,eigvalsh_tridiagonal(d,a*h[:-1],lapack_driver='sterf')]
            for i,ar in enumerate(F): E[i].append(ar)
    E=[np.concatenate(l) for l in E]
    vals=[statistic(ar,N) for ar in E]
    delta=[rho*N*np.max(abs(np.sort(E[i])-np.sort(E[i+1]))) for i in (1,3)]
    print(N,*('%.9f'%v for v in vals),'maximum unfolded level errors',*('%.3g'%v for v in delta))
    return vals

L=np.array([limit(diag,0.),limit(diag,.15),limit(hop,.16)])
print('limits 0, first, second',*('%.9f'%v for v in L))
print('N free first exact1 second exact2')
for N in (52,136,356):
    x=run(N)
assert np.max(abs(np.array(x)[[0,2,4]]-L))<.01
assert np.max(abs(np.array(x)[[2,4]]-x[0]-L[1:]+L[0]))<.001
assert abs(x[1]-x[2])<1e-4 and abs(x[3]-x[4])<1e-4
