import numpy as np
from scipy.integrate import quad
w=.1
B=.08*np.exp(-1.04**2/2-.0916**2/(2*w*w))
U=2*np.sqrt(2*np.pi)*w/np.sqrt(.99)
tail=np.sqrt(2*np.sqrt(2*np.pi)*np.exp(-2.99**2/(2*w*w))/B)
r=np.arange(1,6)*.02
H=.08*np.exp(-(1+r)**2/2-(2*r+r*r+.01)**2/(2*w*w)).sum()
print(B,.02*H/(2*np.pi*w),.8*B/U,tail)
assert .02*H/(2*np.pi*w)>.003 and .8*B/U>.045 and tail<1e-90
for y in (.99,1.,1.01):
    f=lambda x:np.exp(-x*x/4-(x*x-y)**2/(4*w*w))
    N=quad(lambda x:f(x)**2,-3,3,points=[-1,1])[0]
    C=quad(lambda x:f(x-1)*f(x+1),-3,3,points=[0])[0]
    print(y,N,C/N)
    assert B<=C<=N<=U
