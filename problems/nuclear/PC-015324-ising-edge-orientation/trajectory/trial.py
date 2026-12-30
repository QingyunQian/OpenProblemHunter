import numpy as np
delta=1.563
p=2*delta-1
s=-4.
def edge(t,c):
    u=np.full_like(t,0,dtype=complex)
    for i in range(50):u=1j*(t+c*u)**delta
    return s*t+.8*t**2+.6*t**3+u
for c in [-.06,.06]:
    for t in [.05,.005,.0005]:
        grid=np.arange(1,5)*t
        A=edge(grid,c)
        d=np.array([-1,3,-3,1])
        ratio=-(d@A.real)/(d@(delta*A.imag**2/grid))
        print(c,t,ratio,-ratio/(1-s*ratio),-c/(1-s*c))
