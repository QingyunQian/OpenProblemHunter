from fractions import Fraction as F
from scipy.linalg import expm
import numpy as np
x,y,z=F(-5,3),F(7,3),F(16,3)
d,G,B=F(-13,9),F(140,81),6
assert d*d+4*G==9 and x+y+z==B
assert x*y+x*z+y*z==-9-d*B and x*y*z==-2*G*B
g=np.sqrt(float(G))
d=float(d)
h=g*np.sqrt(2)
U,V=[expm(-2j*np.pi*np.array(H)) for H in ([[0,g],[g,d]],[[0,h,0],[h,d,h],[0,h,2*d+B]])]
phase=V[0,0]/U[0,0]**2
print(abs(U[1,0]),np.linalg.norm(V[1:,0]),phase)
assert max(abs(U[1,0]),np.linalg.norm(V[1:,0]),abs(phase-np.exp(-2j*np.pi/3)))<1e-12
Z=np.diag([1.,-1.])
X=np.eye(2)[::-1]
A=(Z+np.sqrt(8)*X)/3
W=expm(-1j*np.pi*A/3)@expm(-1j*np.pi*Z/3)
assert abs(np.trace(W))<1e-12
