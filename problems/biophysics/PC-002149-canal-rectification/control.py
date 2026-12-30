import math
import numpy as np
kT=310*1.380649e-23
sigma=1.67
tr=80*8.8541878128e-12/sigma

for lo in [75,140,235]:
    w=2*np.pi*np.linspace(lo,lo+10,10001)*1e6
    R=.004/(sigma*.0002**2)
    h=1j*w*np.pi*.002**2
    Z=R/(1+1j*w*tr)
    Y=1.e-7+1j*w*5e-12
    for rs,cs in [(0.,0.),(1e4,5e-12)]:
        a=h/((1+Z*1j*w*cs)*(1+rs*Y)+Z*Y)
        y=abs(a)**2
        gain=np.mean((y[1:]+y[:-1])/2)
        b=1/np.sqrt(1.e-7*gain/.010*np.sqrt(6*3600/(2*kT*1e-7)))
        print(lo,rs,cs,gain,b*1.e6)
