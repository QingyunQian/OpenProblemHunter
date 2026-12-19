import numpy as np
A=np.array([1.,4.])
B=A[::-1]
C=np.array([.5,-.5])
d=A-B
w=np.ones(2)
u=d/(d@d)
for delta in np.deg2rad([.3,-.3]):
    r=(A+B)*np.cos(2*delta)+2*C
    assert w@r>9 and abs(u@r)<.34
    Z=np.exp(.71j)*(r+1j*d*np.sin(2*delta))
    angle=np.angle(w@Z)
    recovered=np.arcsin((np.exp(-1j*angle)*(u@Z)).imag)/2
    assert abs(recovered-delta)<1e-13
    print("recovered degrees",np.rad2deg(recovered))
h=np.arcsin(.009/9)
D=.002+.34*np.sin(h)+1-np.cos(h)
assert np.sin(np.deg2rad(.6))+D<.02
bound=np.rad2deg(D/(2*np.sqrt(1-.02**2)))
assert bound<.1
print("conditional worst error in degrees",bound)
