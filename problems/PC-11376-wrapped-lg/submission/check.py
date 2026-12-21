import numpy as np
z=.8
v=.9
a=1-z
b=v*np.sqrt(1-z*z)
th=np.arccos(a/b)
ex=2/np.pi*(b*np.sin(th)-a*th)
assert ex>.16
N=32768
x=np.arange(N)
f=np.zeros(N)
f[:51]=np.sin(np.arange(51)*np.pi/50)**2
f/=np.linalg.norm(f)
D=64
I=abs(np.fft.fft(f))**2/N
u=2*np.pi*D*x/N
F=np.sign(-a-b*np.cos(u))
K=z+z*(F@I)-F@(I*(1+b*np.cos(u)))
print(ex,K-1,I.sum())
assert abs(K-1-ex)<1e-5
