import numpy as np
delta=1.563
p=2*delta-1
s=-4.
def edge(t,c):
    u=np.full_like(t,0,dtype=complex)
    for i in range(50):u=1j*(t+c*u)**delta
    return s*t+.8*t**2+.6*t**3+u

from math import comb
for c in [-.06,0,.06]:
    for t in [.05,.005,.0005]:
        grid=np.arange(1,6)*t
        A=edge(grid,c)
        d=np.array([1,-4,6,-4,1])
        assert np.max(abs(d@(grid[:,None]**np.arange(4))))<1e-12
        ratio=-(d@A.real)/(d@(delta*A.imag**2/grid))
        print('c,step,estimate,slope,target,error tolerance in Re',c,t,ratio,-ratio/(1-s*ratio),-c/(1-s*c),abs(d@A.real)/sum(abs(d)))
        if t<=.005:assert abs(ratio-c)<.001
