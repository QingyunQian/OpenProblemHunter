"""PC-15892. Deterministic pair integrals and seeded stationary draws."""
import numpy as np
from scipy.special import roots_laguerre, roots_legendre
from scipy.optimize import brentq

alpha, z = 18/7, 6/5
g = 0.38                   # pair correlation before centering
t0 = .68
S = 1+8*g/(1-g)
U = (7+S*2**(2*z))/8
pi = np.pi
def angular(s):
    return 1-1.5*s+2*s*s/pi-s**3/(4*pi)
def phi(s):
    return angular(2*s)-angular(s)/(8*(1-2**(-alpha)))
print("critical first zero / side",brentq(phi,.45,.5))
def laboratory(N,n):
    E,w = roots_laguerre(n)
    c = [.22,.27,.33]
    d = [-1.55,0.,1.55]
    R = 5*(N/64)**(1/3)
    v = t0*t0/(.5+E)
    base = U*(v[:,None]+v)
    angular_x,angular_w = roots_legendre(n)
    angular_x = angular_x[:,None,None]
    W = angular_w[:,None,None]*(w[:,None]*w)[None,:,:]/2
    A = 2*R**2+base
    def shell(r):
        inside = w @ (np.exp(-r*r/(4*v))/(2*v)**1.5)
        outside = 0
        for i in range(3):
            for j in range(3):
                B = (c[i]**2+c[j]**2)*R**2+base
                power = r*r*(1-angular_x**2)/A + (r*angular_x-R*(d[i]-d[j]))**2/B
                outside += np.sum(W*np.exp(-.5*power)/(A*np.sqrt(B)))/9
        bias = (1+7*g)/N
        return 7*(g-bias)*inside-(N-8)*bias*outside
    assert shell(0)>0
    r0 = brentq(shell,0,6)
    # Each Gaussian contribution to outside times exp(r²/(4 vmax))
    # is increasing after angular symmetrization, so this root is first.
    assert min(2*R**2,2*min(c)**2*R**2) > 4*t0*t0
    radius2 = U*w@v
    rh=R**2+radius2
    rz=R**2*(np.mean(np.square(c))+np.mean(np.square(d)))+radius2
    return np.array([r0, np.sqrt(2*rh+rz), 1/(1-g)/rh, 1/(1-g)/rz])

for N in [56,72,96]:
    a = laboratory(N,20)
    b = laboratory(N,36)
    print("N, zero, rms radius, kx, kz",N,*b.round(6),"max change",max(abs(a-b)))
    rng=np.random.default_rng(15892+N)
    samples=[]
    for _ in range(10):
        v=rng.normal(size=(500,N//8,8,3))+np.sqrt(g/(1-g))*rng.normal(size=(500,N//8,1,3))
        v/=np.linalg.norm(v,axis=-1,keepdims=True)
        samples.extend(np.linalg.norm(v.mean(axis=(1,2)),axis=-1))
    print("polarization mean, standard error",np.mean(samples),np.std(samples,ddof=1)/np.sqrt(len(samples)))
    E,w=roots_laguerre(36)
    widths=np.array([.22,.27,.33])
    centers=np.array([-1.55,0.,1.55])
    R=5*(N/64)**(1/3)
    a=widths**2+U*t0*t0/R**2/(.5+E[:,None])
    density=lambda t:w@np.mean(np.exp(-.5*(t-centers)**2/a)/np.sqrt(2*pi*a),axis=1)
    vals=np.array([density(t) for t in np.linspace(-1.55,1.55,5)])
    print("scaled vertical densities at centers and midpoints", vals.round(6))
    assert min(vals[::2]) > max(vals[1::2])
