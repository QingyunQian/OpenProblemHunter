import numpy as np
b=5/3
x=np.array([1.,3.,5.])
def L(r,m,v):return r+x*b*m+.5*x*x*b*b*v
y=L(.3,.9,.2)
h=.04
z=L(.3+1.5*b*b*h,.9-2*b*h,.2+h)
assert np.allclose(y[:2],z[:2]) and abs(z[2]-y[2])>.1
w=np.array([15,-10,3])/8
D=y[2]-2*y[1]+y[0]
assert np.allclose([w@y,(y[1]-y[0]-D)/(2*b),D/(4*b*b)],[.3,.9,.2])
g=3*np.sqrt(2*.05**2*(w@w))+.02*abs(w).sum()
print("third log shift, log rate threshold, rate ratio",z[2]-y[2],g,np.exp(g))
