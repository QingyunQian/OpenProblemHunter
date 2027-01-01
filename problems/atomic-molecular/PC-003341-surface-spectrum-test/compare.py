import numpy as np
from scipy.integrate import quad
from scipy.special import gammainc,j0
from scipy.optimize import brentq
def broad(k):
    return k**(-1.4)*(gammainc(.7,(1500*k)**2)-gammainc(.7,(4*k)**2))
def single(k):
    return (1+(106*k)**2)**(-1.5)
def obs(f,d,s=0,order=0):
    return quad(lambda u:u**(3+order)*np.exp(-u)*j0(u*s/(2*d))*f(u/(2*d)),
                0,65,epsabs=1e-12,epsrel=1e-10,limit=300)[0]/(2*d)**4
for f in (broad,single):
    print(f.__name__)
    print('height relative_power local_exponent lateral_half_width')
    for d in [50,100,150,200,300]:
        y=obs(f,d)
        w=brentq(lambda s:obs(f,d,s)-.5*y,0,10*d)
        print(d,round(y/obs(f,100),6),round(obs(f,d,order=1)/y,5),round(w,3))
    print('secant',np.log(obs(f,50)/obs(f,300))/np.log(6))
