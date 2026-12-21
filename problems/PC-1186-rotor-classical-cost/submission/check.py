import numpy as np
j=np.arange(0,12,2)
c=lambda l:l/np.sqrt(abs((2*l-1)*(2*l+1)))
D=np.mean(c(j)**2+c(j+1)**2)
b=2*c(j[1:])*c(j[1:]-1)/len(j)
w=2*j[:-1]+3
print(D,b.sum(),2*b.sum(),(b*w*w).sum()/2)
assert 2*b.sum()>.8 and sum(b)<=min(D,1-D)
for t in np.linspace(0,2*np.pi,131):
    A=D+b@np.cos(w*t)
    B=D-sum(b)+2*b@(np.cos(w*t/2)**2)
    assert abs(A-B)<1e-12
