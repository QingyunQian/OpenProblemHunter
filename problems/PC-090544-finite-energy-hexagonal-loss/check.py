"""Independent finite Fock and convergent lattice checks. Run using Python and NumPy."""
import numpy as np
from math import exp, pi, sqrt, comb, log

def displacement(z, n):
    # Fock compression. Power series from the vacuum and the raising recurrence.
    d = np.zeros((n,n),complex)
    d[0,0] = exp(-abs(z)**2/2)
    r = np.sqrt(np.arange(1,n))
    for i in range(1,n):
        d[i,0] = d[i-1,0]*z/r[i-1]
    for j in range(1,n):
        d[:,j] = -z.conjugate()*d[:,j-1]
        d[1:,j] += r*d[:-1,j-1]
        d[:,j] /= r[j-1]
    return d

def channel(m,g):
    n=len(m)
    b=np.zeros_like(m)
    for l in range(n):
        u=np.array([sqrt(comb(l+i,l)*(1-g)**l*g**i) for i in range(n-l)])
        b[:n-l,:n-l]+=u[:,None]*m[l:,l:]*u[None,:]
    return b

for g in (.15,.5,.81):
    for t in (.44,.69):
        n=72
        h=1-(1-g)*t*t
        s=g*t*t/h
        for a in (1.2+.45j,-.31+.2j,0j):
            f=sqrt(1-t*t)*t**np.arange(n)
            left=channel(f[:,None]*displacement(a,n)*f[None,:],g)
            v=sqrt(1-s)*sqrt(s)**np.arange(n)
            right=exp(-(1-h)*abs(a)**2/(2*h))*v[:,None]*displacement(a/sqrt(h),n)*v[None,:]
            err=np.max(abs(left-right))
            assert err<1e-10, (g,t,a,err)
print('18 Fock/Kraus checks, maximum entry tolerance 1e-10')

a=sqrt(pi/sqrt(3))
b=a*np.exp(1j*pi/3)
X=np.array([[0,1],[1,0]])
Z=np.diag([1,-1])
def site(k,l):
    z=k*a+l*b
    p=np.exp(-1j*pi*k*l/2)*np.linalg.matrix_power(X,k%2)@np.linalg.matrix_power(Z,l%2)
    return z,p

# Compress the joint comb to a finite number basis and check that it has rank one.
for t in (.63,.82):
    n=13
    f=sqrt(1-t*t)*t**np.arange(n)
    m=np.zeros((2*n,2*n),complex)
    for k in range(-15,16):
        for l in range(-15,16):
            z,p=site(k,l)
            m+=np.kron(p,f[:,None]*displacement(z,n)*f[None,:])/2
    ev=np.linalg.eigvalsh(m)
    assert np.max(abs(m-m.T.conj()))<1e-10
    assert np.max(abs(ev[:-1]))<1e-9 and ev[-1]>.9
    print('comb',t,'largest eigenvalue',ev[-1],'other magnitudes <=',max(abs(ev[:-1])))

# Shell estimates. Sum all relative terms through the specified box.
# The printed values illustrate the limit, not certified finite-loss error bars.
for g in (.10,.03,.01,.003,.001):
    h=g+(1-g)*g**3
    s=1-g**3/h
    short=[site(k,l) for k in range(-1,2) for l in range(-1,2) if k*k+k*l+l*l==1]
    e2=0j
    for z,p in short:
        for y,q in short:
            phase=np.exp(1j*(z*y.conjugate()).imag/h)
            e2+=np.trace(p@q)/2*phase*exp(-(1+s)*abs(z+y)**2/(2*(1-s)*h))
    assert abs(e2-6)<1e-9
    cost=(1-h)*a*a/(2*h)
    tail=sum(exp(-cost*(k*k+k*l+l*l-1)) for k in range(-9,10) for l in range(-9,10) if k*k+k*l+l*l>1)
    overlap=exp(-g**3*a*a/((1+sqrt(s))**2*h*h))
    log_ratio=-(1-h)*a*a/h+(1-g)*a*a/g
    assert abs(log_ratio)<2*g and 0<1-overlap<g
    print("loss %.3g  relative tail %.3g  overlap %.9f  squared-amplitude ratio %.9f" %
          (g,tail,overlap,exp(log_ratio)))
