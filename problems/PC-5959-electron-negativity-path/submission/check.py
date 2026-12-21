import numpy as np
d=8
a=.11
b=.12/(d*d-d)
t=np.arccos(.98)
assert (d-1)*t<np.pi/2
R=np.eye(d*d)*b
k=np.arange(d)*(d+1)
R[np.ix_(k,k)]=a*np.cos(np.subtract.outer(np.arange(d),np.arange(d))*t)
assert min(np.linalg.eigvalsh(R))>-1e-12 and abs(np.trace(R)-1)<1e-12
L=np.linalg.eigvalsh(R.reshape((d,)*4).transpose(0,3,2,1).reshape(R.shape))
pred=sum((d-j)*max(0,a*np.cos(j*t)-b) for j in range(1,d))
print((d-1)*(a*.98-b),pred,-L[L<0].sum())
assert abs(pred+L[L<0].sum())<1e-10
