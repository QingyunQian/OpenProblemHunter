import numpy as np
from scipy.integrate import quad
H=lambda y:1/np.cosh(y/2)**2-.5/np.cosh(y/4)**2
y0=4*np.arccosh(1/np.sqrt(3-np.sqrt(5)))
I=4*(np.tanh(y0/2)-np.tanh(y0/4))
assert abs(H(y0))<1e-13 and y0<4
assert abs(quad(H,-y0,y0)[0]-I)<1e-12
for w in (1,4,10,20):
    D=quad(H,-w/2,w/2)[0]/w
    assert 2*D<=min(1,8/w)+1e-12 and D<=I/w+1e-12
    print("width over t, D over A",w,D)
print("positive kernel area",I)
