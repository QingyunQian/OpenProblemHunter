import numpy as np
from math import pi
def lattice(L,R,k):
    A=np.arange(-L,L+1)**2
    n=A[:,None]+A[None,:]
    s=z=0.
    for j in range(L+1):
        t=(n+j*j).ravel()
        t=t[t>0]
        x=2*pi*R*np.sqrt(t)
        W=3*(np.sin(x)-x*np.cos(x))/x**3
        s+=(1+(j>0))*np.sum(W**2/t**2)
        z+=(1+(j>0))*np.sum(1./t**2)
    e=26*36/(2*pi*R)**4/(5*L**5)
    print('L, Z(R), truncation upper bound, ratio interval, leading mean excess',L,s,e,(s/(z+26/L),(s+e)/z),3/8*s*(k/(2*pi))**4)
    return s,e
s,e=lattice(48,.15,.25)
t,f=lattice(160,.15,.25)
assert s<=t<=s+e and 7e-6<3/8*t*(.25/(2*pi))**4<9e-6

# A periodic nonlinear manufactured solution with positive mean-one density.
x=2*pi*np.arange(512)/512
for h in [.03,.01,.003]:
    p=2
    u=1+h*np.cos(x)
    u*=np.mean(u**(-p))**(1/p)
    d=u.mean()-1
    a,b=u.min(),u.max()
    m,M=p*b**(-p-1),p*a**(-p-1)
    D=max(M-p,p-m)
    k2=(np.fft.fftfreq(len(x),1/len(x))*2*pi)**2
    rho=u**(-p)-.1*np.fft.ifft(k2*np.fft.fft(u)).real
    assert rho.min()>0 and abs(rho.mean()-1)<1e-13
    v=np.fft.ifft(np.fft.fft(1-rho)/(.1*k2+p)).real
    Z=np.mean(v*v)
    lo=(p+1)*Z/(2*b**(p+2)*(1+D/p)**2)
    hi=(p+1)*Z*(1+D/m)**2/(2*a**(p+2))
    assert lo<=d<=hi
    print('amplitude, lower, actual, upper, actual/leading',h,lo,d,hi,d/(1.5*Z))
