import numpy as np
from itertools import product
S=[-1,0,1]
states=list(product([-1,1],S))
def mats(b):
 x=np.exp(-b/4)
 w=lambda i,j:x**((i-j)**2)
 R=lambda j:x if j==0 else x**4
 C=lambda i,j:sum(w(i,a)*w(a,j) for a in S)
 return np.array([[[R(j)*R(l)*f(i,j,k,l) for k,l in states] for i,j in states]
                  for f in [lambda i,j,k,l: (i==k)*C(j,l),lambda i,j,k,l:w(i,k)*w(j,l),lambda i,j,k,l:(j==l)*C(i,k)]])
for beta in (2.35,2.4,2.45,2.5,2.55,2.6,2.65,2.7,2.75,2.8,2.85):
 a,b,c=mats(beta)
 M=np.block([[b,a,c,a*0,c*0],[b,0*a,c,a,c*0],[b,a,0*c,0*a,c],[b,0*a,c,0*a,0*c],[b,a,0*c,0*a,0*c]])
 print(beta,np.linalg.eigvalsh(a+b+c)[-1],max(abs(np.linalg.eigvals(M))))
