import numpy as np
m=np.arange(-2,3)
x=np.pi*np.arange(512)/512
def E(t,k):
    a=np.exp(2j*np.outer(x,m)-2j*np.pi*t*m*m).sum(axis=1)
    return np.mean(abs(a)**2*np.cos(k*x))/len(m)
A,B,C=E(0,2),E(.5,2),E(.25,4)
print(A,B,C,C+(A-B)**2/2)
assert np.allclose([A,B,C],[.8,-.8,.6])
for d in np.linspace(-2,2,41):
    z=np.exp(1j*np.arccos(d/2))
    w=-z
    assert abs((z*w).real+.5*(z.real-w.real)**2-1)<1e-12
