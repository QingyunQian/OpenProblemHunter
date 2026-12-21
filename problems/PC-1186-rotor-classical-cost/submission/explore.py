import numpy as np
from scipy.linalg import eigh
for n in [2,3,4,6,9,15]:
 j=np.arange(n)*2
 b=lambda l:l/np.sqrt(abs((2*l-1)*(2*l+1)))
 q=np.diag(b(j)**2+b(j+1)**2)
 v=b(j[1:])*b(j[1:]-1)
 q+=np.diag(v,1)+np.diag(v,-1)
 H=np.diag(j*(j+1))
 W=np.diag(v*(2*j[1:]-1)**2/4,1)
 W=W+W.T-H
 for u in [0.,.1,1,10,50]:
    x=eigh(W+q*u)[1][:,-1]
    if x[0]<0:x*=-1
    if x@W@x>0:print(n,u,round(x@q@x,4),round(x@W@x,4),x[:6])
