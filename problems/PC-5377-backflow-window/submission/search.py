import numpy as np
for n in (128,192,256):
 h=1/32
 x,w=np.polynomial.legendre.leggauss(7)
 u=(np.arange(n)[:,None]+1/32+(1+x)/2).ravel()*h
 v=u[:,None]
 A=-(v+u)/np.pi*np.sinc((v**2-u**2)/np.pi)
 T=np.einsum('ijkl,j,l->ik',A.reshape(n,7,n,7),w,w)*h/4
 l,b=np.linalg.eigh(T)
 c=np.rint(b[:,-1]*100000).astype(int)
 z=(np.arange(n)+0.53125)*h
 a=h*abs(c).sum()**2/(c@c)
 d=h*abs(c)@z*abs(c).sum()/(c@c)
 print(n,l[-1],c@T@c/(c@c),a,d)
 if n==256:open('weights','w').write(str(c.tolist()))
